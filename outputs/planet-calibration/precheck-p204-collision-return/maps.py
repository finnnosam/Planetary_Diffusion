"""Make equal-area maps from the saved development worlds and the selected Earth Motion pair.

Run at the project root with PYTHONPATH=. and NUMBA_NUM_THREADS=2.
Use maps.py linear exact, then maps.py reserve (or breakup if selected).
Run lowlands.py with those same settings to highlight the largest connected lowlands.
Run warning_map.py for the rejected site-only trial. After the decision use
maps.py guided assemble --current reserve for the selected rule.
The rules refer to stored runs, never to the live PARAMS dictionary.
"""
import argparse
import json

import numpy as np
from PIL import Image

from planet_earth.reference import ice_mask
from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid, terrain
from planet_reviews.elevation_shading import CMAP, NORM
from planet_reviews.geography import marine_surface, wmedian
from scripts.earth_drift import snapshot
from scripts.earth_history import projection, read_earth

OUT = OUTPUTS/'planet-progress-204'
CAL = OUTPUTS/'planet-calibration'
PREVIOUS = CAL/'sweep-20261212-212628'
SWEEP = CAL/'sweep-20261213-115929'
ARMS = {'linear': PREVIOUS/'lake_fill_rule-linear', 'exact': PREVIOUS/'lake_fill_rule-exact',
        'breakup': SWEEP/'lake_fill_rule-exact_backarc_strip-breakup',
        'reserve': SWEEP/'lake_fill_rule-exact_backarc_strip-reserve'}
PAIRS = {'exact': ('earth-motion-193', 'complete'), 'breakup': ('earth-motion-198', 'forced'),
         'reserve': ('earth-motion-198-conserved', 'forced')}
DATES = [250, 180, 120, 80, 40, 20, 0]
SEEDS = list(range(1001, 1007))
H = 960
VIEWS = ('raw', 'marine')


def view(g):
    """Inverse Mollweide projection directly to the nearest model node, with north up."""
    y, x = np.ogrid[:H, :2*H]
    a, b = (x+.5)/H-1., 1.-2.*(y+.5)/H
    mask = a*a+b*b < 1.
    row, col = np.nonzero(mask)
    theta = np.arcsin(b[row, 0])
    lon = np.pi*a[0, col]/np.cos(theta)
    lat = np.arcsin((2.*theta+np.sin(2.*theta))/np.pi)
    xyz = np.column_stack([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    native = nearest_nodes(g, xyz)
    same, i, j = projection(H)
    np.testing.assert_array_equal(same, mask)
    np.testing.assert_array_equal(i, np.floor((np.pi/2-lat)*180./np.pi))
    np.testing.assert_array_equal(j, np.floor((np.pi+lon)*180./np.pi))
    return mask, native, i*360+j


def render(pixels, z, stem, historical=False):
    mask, native, one = pixels
    nodes = one if historical else native
    assert np.isfinite(z).all()
    # Keep zero in the water colour even in the colormap's narrow shoreline transition.
    source = CMAP(NORM(np.where(z <= 0., np.minimum(-1.21, z), z)), bytes=True)
    rgba = np.zeros((*mask.shape, 4), np.uint8)
    rgba[mask] = source[nodes]
    assert np.all(rgba[mask, 3] == 255)
    image = OUT/'maps'/(stem+'.png')
    Image.fromarray(rgba).save(image, compress_level=3)
    return 'maps/'+image.name


def stats(g, z, valid):
    dry = valid & (z > 0.)
    a = g.area
    return dict(land=100*a[dry].sum()/a[valid].sum(), median=wmedian(z[dry], a[dry]),
                high=100*a[dry & (z > 1000.)].sum()/a[dry].sum())


def images(pixels, g, z, mask, stem, reviewed=None):
    records = {}
    for kind, heights in zip(VIEWS, [z, marine_surface(z, g)[0]], strict=True):
        values = stats(g, heights, mask)
        if reviewed:
            k = '' if kind == 'raw' else '_marine'
            np.testing.assert_allclose(values['land'], reviewed[k]['land']*100, rtol=1.e-11, atol=0.)
            assert np.isclose(100*g.area[mask & (heights >= 2000.)].sum()/g.area[mask & (heights > 0.)].sum(),
                              reviewed[k]['high2'], rtol=1.e-10)
        records[kind] = dict(src=render(pixels, heights, stem+'-'+kind), **values)
    return records


def load(path):
    return json.loads(path.read_text())


def write(out, data):
    out.write_text(json.dumps(data, allow_nan=False, indent=1), encoding='utf-8')


def comparable(arm, seed):
    src = arm/f'seed{seed}'
    fields = load(src/'stats.json')
    assert fields['years'] == 250 and fields['n'] == 217 and fields['seed'] == seed
    p = fields['params_effective'].copy()
    assert p['threads'] == 2 and p['water_volume_km3'] == 1335000000
    switches = p.pop('lake_fill_rule'), p.pop('backarc_strip', 'any')
    return p, switches


def generate(g, pixels, key):
    arm = ARMS[key]
    review = load(arm.parent/'reviews/geography.json')
    valid = np.ones(g.size, bool)
    ice_free = ~ice_mask(g)
    data = {}
    if key == 'exact':
        with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
            earth = d['elevation_m'].astype(float)
        rows = {k: review['earth'+k] for k in ('', '_marine')}
        modern = images(pixels, g, earth, ice_free, 'modern', rows)
        write(OUT/'modern.json', modern)
    for seed in SEEDS:
        p, setting = comparable(arm, seed)
        ref, _ = comparable(ARMS['exact'], seed)
        assert p == ref and setting == (key if key in ('linear', 'exact') else 'exact',
                                        'any' if key in ('linear', 'exact') else key)
        data[seed] = frames = {}
        for age in DATES:
            with np.load(snapshot(arm, seed, age)) as d:
                assert d['time_myr'] == -age
                z = d['elevation_m'].astype(float)
            if age == 250:
                with np.load(snapshot(ARMS['exact'], seed, age)) as original:
                    np.testing.assert_array_equal(z, original['elevation_m'])
            verified = None
            if age == 0:
                rows = review[arm.name][f'seed{seed}']
                verified = {k: rows['end'+k] for k in ('', '_marine')}
            frames[age] = images(pixels, g, z, valid, f'{key}-{seed}-{age}', verified)
        print(key, seed, 'present land', round(frames[0]['raw']['land'], 2), flush=True)
    write(OUT/(key+'.json'), data)


def guided(g, pixels, current):
    from scripts.earth_motion import score

    folder, replay = PAIRS[current]
    root = OUTPUTS/folder
    atlas = 'comparison' if replay == 'forced' else 'comparison-'+replay
    benchmark = load(root/atlas/'metrics.json')
    assert benchmark['forced_folder'] == replay and benchmark['coverage']['complete_host_search']
    if current == 'reserve':
        assert benchmark['coverage']['unread_carried'] == 2
    index = equirect_nodes(g, 720)
    scores = benchmark['scores']['1']
    for kind in VIEWS:
        rows = {int(age): [r[kind] for r in triplet] for age, triplet in benchmark['terrain']['1'].items()}
        assert score(rows) == scores[kind]
    data = dict(link='../'+folder+'/'+atlas+'/index.html', current=current, frames={}, scores=scores)
    for age in DATES:
        ref = read_earth(age)
        frames = [ref]
        for path in (snapshot(root/'historical', 0, age), root/replay/f'{age:03d}.npz'):
            with np.load(path) as d:
                assert d['time_myr'] == -age
                frames.append(reduce_grid(d['elevation_m'][index], 4))
        expected = benchmark['terrain']['1'][str(age)]
        data['frames'][age] = row = []
        for i, z in enumerate(frames):
            row.append({})
            filled = marine_surface(z.ravel(), grid(180))[0].reshape(z.shape)
            for kind, surface in zip(VIEWS, (z, filled), strict=True):
                r = terrain(surface)
                assert r == expected[i][kind], (age, i, kind)
                stem = f'guided-{current}-{i}-{age}-{kind}'
                row[-1][kind] = dict(src=render(pixels, surface.ravel(), stem, True),
                                     land=r['land_pct'], median=r['median_m'], high=r['above_1km_pct_land'])
        print('Historical atlas matched at', age, flush=True)
    write(OUT/'guided.json', data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work', nargs='+', choices=(*ARMS, 'guided', 'assemble'))
    parser.add_argument('--current', choices=tuple(PAIRS))
    args = parser.parse_args()
    (OUT/'maps').mkdir(parents=True, exist_ok=True)
    if any(k in args.work for k in ('guided', 'assemble')) and not args.current:
        parser.error('Use --current with the adopted setting')
    if args.work != ['assemble']:
        g = CubeSphere(217)
        pixels = view(g)
    for name in args.work:
        if name == 'guided':
            guided(g, pixels, args.current)
        elif name == 'assemble':
            from map_pages import assemble
            from lowlands import LEGEND
            worlds = {k: load(OUT/(k+'.json')) for k in dict.fromkeys(('linear', 'exact', args.current))}
            data = dict(ages=DATES, seeds=SEEDS, worlds=worlds, modern=load(OUT/'modern.json'),
                        earth=load(OUT/'guided.json'), current=args.current, legend=LEGEND)
            for key, group in {**worlds, 'modern': {0: {0: data['modern']}}}.items():
                low = load(OUT/('low-'+key+'.json'))
                for dates in group.values():
                    for pair in dates.values():
                        for row in pair.values():
                            row['low'] = low.pop(row['src'])
                assert not low
            assert data['earth']['current'] == args.current
            if args.current == 'reserve':
                from geotiff import export
                data['earth']['geotiff'] = export(OUT)
            assemble(OUT, data)
        else:
            generate(g, pixels, name)


if __name__ == '__main__':
    main()
