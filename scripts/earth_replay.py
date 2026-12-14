"""Prescribe the first ten rigid stages, stopping at the first change in topology."""
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_reviews.atlas_terrain import grid, readings, reduce_grid
from scripts.earth_drift import points, stage
from scripts.earth_history import COLORS, code, projection, read_earth, turnover
from scripts.earth_relief import coast_label, restore
from scripts import earth_lowlands
from scripts.historical_start import Driven, HistoricalSim, historical, reconstruction
from scripts.plate_origins import monitor


def restored(out, changes, forced):
    info = json.loads((out/'initial.json').read_text())
    if info['changes'] != (changes or {}):
        raise ValueError('Replay parameters differ from Earth Start')
    # Before pass 206 the mantle always used eased interpolation. Pass
    # the old value to construction so both the driver and mantle see it.
    if 'residual_time' not in info.get('params_effective', info['changes']):
        changes = {'residual_time': 'ease', **(changes or {})}
    slabs = out/'slabs.npz' if info.get('inherited_slabs') else None
    sim, meta = historical(out/'initial.npz', 0, changes, sim_class=Driven if forced else HistoricalSim,
                           slabs=slabs, slabs_only=info.get('slabs_only', False),
                           mean_start=info.get('mean_start', False))
    # Earlier starts proposed a new continental strip for any
    # positive supply. This switch acts only after initialization.
    if ('backarc_strip' not in info.get('params_effective', info['changes'])
            and 'backarc_strip' in getattr(sim, 'p', {})):
        sim.p['backarc_strip'] = 'any'
    restore(out, sim)
    return sim, meta


def rotations(ids):
    """Verify the topology at each departure date and get the one-Myr rotations."""
    import pygplates as pg

    model, features = reconstruction()
    result = []
    for t in range(250, 240, -1):
        resolved = []
        pg.resolve_topologies(features, model, resolved, float(t))
        if (not all(isinstance(r, pg.ResolvedTopologicalBoundary) for r in resolved)
                or sorted(r.get_feature().get_reconstruction_plate_id() for r in resolved) != sorted(ids)):
            raise ValueError(f'Changed reconstruction topology at {t} Ma')
        row = []
        for k in ids:
            rotation = model.get_rotation(t-1., k, float(t), use_identity_for_missing_plate_ids=False)
            if rotation is None:
                raise ValueError(f'Missing stage for {k} at {t} Ma')
            pole, angle = rotation.get_euler_pole_and_angle()
            matrix = np.column_stack([(rotation*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])
            row.append((np.array(pole.to_xyz()), angle, matrix))
        result.append(row)
    return result


def prescribe(sim, row):
    """Return the expected accumulated rotations from independent pyGPlates vectors."""
    expected = []
    if sim.p['dt_myr'] != 1. or [p.id for p in sim.plates] != list(range(len(row))):
        raise ValueError('The rigid replay requires unchanged plate IDs and one-Myr steps')
    for pl, (axis, angle, matrix) in zip(sim.plates, row, strict=True):
        pl.axis = (axis if angle >= 0 else -axis)/np.linalg.norm(axis)
        pl.speed = abs(angle)*sim.g.radius/1e4
        expected.append(matrix@pl.Q)
    return expected


def run(out, changes, forced):
    sim, meta = restored(out, changes, forced)
    series = rotations(meta['initial_ids']) if forced else None
    index = equirect_nodes(sim.g, 720)
    xyz = points(2400)
    idx = nearest_nodes(sim.g, xyz)
    c = sim.world['cont'][idx]
    x, pid = xyz[c], sim.owner[idx[c]]
    maps, rows = [], []
    paths = earth_lowlands.LowlandPaths(sim)
    name = 'prescribed' if forced else 'free'
    for i in range(11):
        if i:
            if forced:
                expected = prescribe(sim, series[i-1])
            sim.step()
            paths.advance(sim)
            if forced and (sim.events or [p.id for p in sim.plates] != list(range(len(meta['initial_ids'])))):
                raise ValueError(f'Unexpected model plate change at {sim.t}')
            if forced:
                np.testing.assert_allclose([pl.Q for pl in sim.plates], expected, rtol=0, atol=1e-8)
        st = sim.state()
        row = monitor(sim, st)
        if meta['inherited_slabs']:
            record = sim.mantle.flow.record
            np.testing.assert_allclose(record.total_mass()+record.exited_kg, record.deposited_kg, rtol=1e-10)
            row['slab_mass_kg'] = record.total_mass()
        m = reduce_grid(st['elevation_m'][index], 4)
        maps.append(m)
        rows.append(dict(**row, **readings(m), turnover=turnover(maps[0] > 0, m > 0),
                         rotations={pl.id: pl.Q.tolist() for pl in sim.plates}))
        print(name, 250-i, 'Ma   median', round(rows[-1]['raw']['median_m']), 'm', flush=True)
    keep = np.isin(pid, [pl.id for pl in sim.plates])
    y = np.empty_like(x)
    for pl in sim.plates:
        y[pid == pl.id] = x[pid == pl.id]@pl.Q.T
    np.save(out/f'{name}.npy', maps)
    return dict(series=rows, events=sim.events, motion=stage(x[keep], y[keep], pid[keep], len(x)),
                lowlands=paths.finish(sim, out, name))


def replay(out, changes):
    with ProcessPoolExecutor(2) as pool:
        a, b = (pool.submit(run, out, changes, flag) for flag in (False, True))
        results = dict(free=a.result(), prescribed=b.result())
    maps = [np.load(out/f'{key}.npy') for key in results]
    np.testing.assert_array_equal(maps[0][:2], maps[1][:2])
    area = grid(180).area
    left, right = (z[-1].ravel() for z in maps)
    both = (left > 0) & (right > 0)
    initial = json.loads((out/'initial.json').read_text())
    results.update(both_land_pct=100*area[both].sum()/area.sum(),
                   coast_fit=initial.get('coast_fit'), mean_start=initial.get('mean_start', False),
                   mean_abs_height_difference_m=np.average(abs(left[both]-right[both]), weights=area[both]),
                   disagree_pct=100*area[(left > 0) != (right > 0)].sum()/area.sum(),
                   reconstruction={t: readings(read_earth(t)) for t in (250, 245, 240)})
    (out/'replay.json').write_text(json.dumps(results, indent=2, allow_nan=False))
    poster(out)
    earth_lowlands.poster(out)


def poster(out):
    """Replot a completed replay with the same bands as the long-run atlas."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    data = json.loads((out/'replay.json').read_text())
    maps = {k: np.load(out/f'{k}.npy') for k in ('free', 'prescribed')}
    ink = '#17344b'
    fig = plt.figure(figsize=(15, 10), facecolor='#f7f5ee')
    title = 'The first ten million years'
    if data.get('coast_fit'):
        title += '   /   '+coast_label(data['coast_fit'])
    fig.text(.035, .942, title, color=ink, fontsize=23, weight='bold')
    description = ('Both start with the mean random background at 250 Ma. The right column follows reconstructed rotations.'
                   if data.get('mean_start') else
                   'Both simulations start with the same crust. Only the right column follows reconstructed rotations after the first step.')
    fig.text(.035, .904, description,
             color=ink, fontsize=13)
    mask, i, j = projection(400)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    for col, (key, label) in enumerate([('reconstruction', 'Reconstructed Earth'), ('free', 'Free motion'),
                                        ('prescribed', 'Prescribed motion')]):
        x = .209+col*.309
        fig.text(x, .848, label, color=ink, fontsize=15, weight='bold', ha='center')
        for row, age in enumerate((250, 245, 240)):
            y = .614-row*.258
            if col == 0:
                fig.text(.042, y+.103, f'{age}\nMa', color=ink, fontsize=13, ha='center', weight='bold')
                z = read_earth(age)
                r = data[key][str(age)]['raw']
            else:
                z = maps[key][250-age]
                r = data[key]['series'][250-age]['raw']
            ax = fig.add_axes([x-.145, y+.006, .29, .213])
            ax.axis('off')
            image = np.zeros((*mask.shape, 4))
            image[mask] = palette[code(z[i, j])]
            ax.imshow(image, interpolation='nearest')
            fig.text(x, y-.012, f"{r['land_pct']:.1f}% land   /   Median {r['median_m']:.0f} m   /   "
                     f"{r['above_1km_pct_land']:.1f}% above 1 km", color=ink, fontsize=11, ha='center')
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shallow water', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4']
    fig.legend(handles=[Patch(color=c, label=s) for c, s in zip(COLORS, bands, strict=True)],
               loc='center', bbox_to_anchor=(.51, .05), ncol=10, frameon=False, labelcolor=ink, fontsize=11)
    fig.text(.51, .013, 'Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0   /   '
             'Müller et al. (2019) rigid rotations   /   Only 250 Ma informs the initial heights',
             color=ink, ha='center', fontsize=10)
    fig.savefig(out/'replay.png', dpi=115)
    plt.close(fig)
