"""Joint crust and shoreline budgets on the common PALEOMAP grid, including the older parent."""
import json
import h5py
import numpy as np
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid
from scripts.earth_history import equirect_nodes, read_earth, reduce_grid
from recover import OUT, REF, ROOT, AGES
from shore import regions, compare

DATES = list(range(250, -1, -10))


def proxy(g, t):
    path, = (DATA/'Muller2019').glob(f'**/*Tectonics_v2.0_AgeGrid-{t}.nc')
    with h5py.File(path) as f:
        def index(axis, x):
            u = f[axis][:]
            return np.rint((x-u[0])/(u[1]-u[0])).astype(int)
        i = index('lat', np.degrees(np.arcsin(g.xyz[:, 2])))
        j = index('lon', np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0])))
        return np.isnan(f['z'][:][i, j])


def inputs(g, idx, t):
    name = REF/f'{t}.npz' if t in AGES else ROOT/'forced'/f'{t:03}.npz'
    with np.load(name) as f:
        c, h = f['continental'], f['elevation_m'].astype(float)
        z = reduce_grid(h[idx], 4)
        if t in AGES:
            np.testing.assert_array_equal(f['z'], z)
        else:
            assert f['time_myr'] == -t
    return c, h, z


def joint(g, c, old):
    m = regions(g, c)
    ref = regions(g, old)
    both = m['interior'] & ref['interior']
    joint = dict(common=both, near=c & old & ~both, lost=old & ~c, added=c & ~old, neither=~c & ~old)
    assert np.all(sum(joint.values()) == 1)
    return dict(**m, **joint)


def run():
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    atlas = grid(180)
    current = json.loads((OUT/'shore.json').read_text())['dates']
    result = {}
    for age in DATES:
        c, h, z = inputs(g, idx, age)
        old = proxy(g, age)
        if age == 250:
            np.testing.assert_array_equal(c, old)
        masks = joint(g, c, old)
        parts = {k: reduce_grid(m[idx], 4).ravel() for k, m in masks.items()}
        ref = read_earth(age).astype(float).ravel()
        row = dict(sim_cont=100*g.area[c].sum()/g.area.sum(), proxy_cont=100*g.area[old].sum()/g.area.sum())
        for mode in ['raw', 'marine']:
            d = compare(atlas, z.ravel(), ref, atlas.area, parts, h, g.area, mode == 'marine')
            for arm in d.values():
                for key in ['deficit','extra','missed']:
                    total = sum(arm['areas'][k][key] for k in ['common','near','lost','added','neither'])
                    np.testing.assert_allclose(total, arm[key], atol=1e-8)
            row[mode] = d
            if age in AGES:
                assert d['actual']['wrong'] == current[str(age)][mode]['actual']['wrong']
        result[age] = row
        print(age, 'continental % sim/ref, land sim/ref, raw net, marine net',
              *np.round([row['sim_cont'], row['proxy_cont'], row['raw']['actual']['land'],
                         row['raw']['reference']['land'], row['raw']['actual']['deficit'],
                         row['marine']['actual']['deficit']], 2))
    (OUT/'history.json').write_text(json.dumps(result, indent=2, allow_nan=False))
    for mode in ('raw','marine'):
        series = np.array([r[mode]['actual']['deficit'] for r in result.values()])
        threshold = series[-9:].mean()/2
        print(mode, 'half', threshold, 'first 3', next(age for i, age in enumerate(DATES[:-2])
                                                       if min(series[i:i+3]) > threshold))
        for k in ['common','near','lost','added','neither']:
            print(k, 'missed extra deep net', *np.round([np.mean([result[t][mode]['actual']['areas'][k][m]
                  for t in AGES]) for m in ('missed','extra','deep','deficit')], 3))


if __name__ == '__main__':
    run()
