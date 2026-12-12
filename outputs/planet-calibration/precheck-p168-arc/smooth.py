"""Pass 168. What holds up the smooth interior of default development worlds?"""
from pathlib import Path
import sys

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from planet_reviews.geography import Geo, _ring_extrema
from planet_tectonics.deep_crust import densified_mass
from planet_tectonics.isostasy import sediment_column
from planet_tectonics.lithosphere import elevation_term


def distribution(z, geo):
    a = geo.g.area
    lo, hi, ok = _ring_extrema(z, geo.valid, geo.nb, 4)
    smooth = ok & (lo > 0) & (hi-lo < 300.)
    weights = a[smooth]
    bins = np.histogram(z[smooth], [0, 200, 500, 1000, 2000, np.inf], weights=weights)[0]
    return smooth, 100*bins/weights.sum()


def sample(d, geo, p):
    z = d['elevation_m'].astype(float)
    smooth, bins = distribution(z, geo)
    a, cont = geo.g.area, d['continental']
    rm = p['rho_mantle']
    t = d['crust_thickness_m'].astype(float)
    bulk, mass, _ = sediment_column(d['sediment_m'].astype(float), cont, p)
    crust = (p['cont_ref_elev_m']+(t-p['cont_ref_thick_m'])*(rm-p['rho_crust'])/rm
             -densified_mass(t, mass, cont, p)/rm)
    sediment = bulk-mass/rm
    thermal = elevation_term(d['lithosphere_age_myr'].astype(float), p)
    dyn = d['dynamic_topography_m'].astype(float)
    sea = np.full_like(z, -float(d['sea_level_m']))
    other = z-crust-sediment-thermal-dyn-sea
    groups = []
    for group in (z < 500., z >= 500.):
        m = smooth & cont & group
        groups.append([np.average(v[m], weights=a[m]) for v in
                       (z, crust, sediment, thermal, dyn, sea, other, t, bulk)])
    return bins, 100*a[smooth & cont].sum()/a[smooth].sum(), np.array(groups)


def illustration(g, sweep, earth, model):
    """Plot a representative endpoint and the complete nine-save mean separately."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p164-shore'))
    from atlas import projection, INK, PAPER, plt
    from matplotlib.colors import to_rgba_array
    from matplotlib.patches import Patch

    geo = Geo(g)
    examples = []
    for seed in range(1001, 1007):
        with np.load(sweep/f'arc_load_rule-reset/seed{seed}/snapshots/t+0000.0.npz') as d:
            z = d['elevation_m'].astype(float)
        _, bins = distribution(z, geo)
        examples.append((abs(bins[:2].sum()-model[:2].sum()), seed, z))
    _, seed, sample_z = min(examples)
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
        earth_z = d['elevation_m'].astype(float)
    mask, ix = projection(g)
    fig = plt.figure(figsize=(13, 7.6), facecolor=PAPER)
    fig.text(.046, .918, 'Smooth interiors sit too high in the model', fontsize=22, weight='bold', color=INK)
    fig.text(.047, .861, 'Highlighted cells have four dry rings of neighbours and less than 300 m of local relief.',
             color=INK, fontsize=12)
    colors = ['#203950', '#bac7cb', '#22b49e', '#ff8946', '#465c70']
    for j, (z, grid, name) in enumerate([(earth_z, Geo(g, ~ice_mask(g)), 'Earth   /   ETOPO'),
                                         (sample_z, geo, f'Default world   /   {seed} at present')]):
        ax = fig.add_axes([.046+.468*j, .395, .438, .375])
        flat, bins = distribution(z, grid)
        group = np.where(z > 0., 1, 0)
        group[flat] = np.where(z[flat] < 500., 2, 3)
        group[~grid.valid] = 4
        img = np.zeros((*mask.shape, 4))
        img[mask] = to_rgba_array(colors)[group[ix]]
        ax.imshow(img, interpolation='nearest')
        ax.axis('off')
        ax.set_title(name, fontsize=12, loc='left', weight='bold', color=INK, pad=7)
        ax.set_title(f'{bins[:2].sum():.1f}% below 500 m', fontsize=11, loc='right', color=INK, pad=7)
    labels = ['Below 500 m', '500 m or higher', 'Other land', 'Water', 'Ice mask']
    fig.legend(handles=[Patch(color=colors[i], label=s) for i, s in zip([2, 3, 1, 0, 4], labels)],
               loc='center', ncol=5, bbox_to_anchor=(.5, .35), frameon=False, fontsize=11, labelcolor=INK)
    fig.text(.046, .265, 'Share of smooth interior by elevation', color=INK, fontsize=13, weight='bold')
    for j, (label, row) in enumerate([('Earth', earth), ('Six worlds', model)]):
        y = .187-.068*j
        fig.text(.046, y, label, fontsize=11, color=INK)
        for i, x in enumerate(row):
            pos = .29+.146*i
            if not j:
                band = ('0–200 m', '200–500 m', '500–1,000 m', '1–2 km', '≥2 km')[i]
                fig.text(pos, y+.051, band, fontsize=10, ha='center', color=INK)
            fig.text(pos, y, f'{x:.1f}%', fontsize=13, ha='center', weight='bold',
                     color=('#007566' if i < 2 else '#a74a1d'))
    fig.text(.046, .038, '46 km grid   /   Model means use 54 maps over 40 Myr. The example endpoint is closest '
             'to the mean share below 500 m.', fontsize=10, color=INK)
    fig.savefig(sweep/'reviews/smooth.png', dpi=120)
    plt.close(fig)


def main(sweep):
    g = CubeSphere(217)
    geo = Geo(g)
    print('Area % by elevation 0-200, 200-500, 500-1000, 1000-2000 and >=2000 m')
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
        _, earth = distribution(d['elevation_m'].astype(float), Geo(g, ~ice_mask(g)))
        print('Earth', earth)
    rows = []
    for seed in range(1001, 1007):
        src = sweep/'arc_load_rule-reset'/f'seed{seed}'
        p = run_params(src)
        samples = []
        for t in range(-40, 1, 5):
            with np.load(src/f'snapshots/t{t:+07.1f}.npz') as d:
                samples.append(sample(d, geo, p))
        rows.append(tuple(np.mean(v, axis=0) for v in zip(*samples)))
    bins, continental, groups = map(np.array, zip(*rows))
    print('Model', bins.mean(axis=0), 'continental %', continental.mean())
    illustration(g, sweep, earth, bins.mean(axis=0))
    print('500-1000 share of high, from mean bins', bins[:, 2]/bins[:, 2:].sum(axis=1))
    print('Mean m         low    high     gap    gap by seed')
    for name, (low, high) in zip(('height', 'crust', 'sediment', 'thermal', 'mantle', '-sea', 'other',
                                  'thickness', 'bulk'), groups.T):
        print(f'{name:10} {low.mean():7.1f} {high.mean():7.1f} {(high-low).mean():7.1f}', np.round(high-low, 1))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
