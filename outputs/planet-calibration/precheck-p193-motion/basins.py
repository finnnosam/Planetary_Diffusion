"""Connectivity at fixed sea level. Run from root with PYTHONPATH=. and NUMBA_NUM_THREADS=2."""
import json
from pathlib import Path

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_reviews.atlas_terrain import grid, reduce_grid, terrain
from planet_reviews.geography import marine_surface
from planet_tectonics.graphops import components
from scripts.earth_drift import snapshot
from scripts.earth_history import read_earth

SW = OUTPUTS/'planet-calibration/sweep-20261212-212628'
G = CubeSphere(217)
LATE = list(range(40, -1, -5))


def lowlands(g, z, valid, area):
    low = valid & (z > 0) & (z < 200)
    mass = area[low]

    def best(allowed):
        # Bridges join components but do not add any mass to them.
        ids = components(allowed, g.nbr)[low]
        return float(np.bincount(ids, weights=mass).max(initial=0.))

    base = best(low)
    wet = best(low | (valid & (z <= 0) & (z >= -50)))
    high = best(low | (valid & (z >= 200) & (z < 250)))
    both = best(valid & (z >= -50) & (z < 250))
    assert base <= min(wet, high)+1e-8 <= both+2e-8
    return dict(total=mass.sum(), largest=base, share=base/mass.sum(), wet=wet, high=high, both=both)


def native():
    area = G.area/1e12
    earth = np.load(OUTPUTS/'planet-reference/earth-n217.npz')['elevation_m'].astype(float)
    geo = json.loads((SW/'reviews/geography.json').read_text())
    rows = []
    for name in ['earth', 'linear', 'exact']:
        seeds = range(1001, 1007) if name != 'earth' else [0]
        for seed in seeds:
            for age in (LATE if seed else [0]):
                if seed:
                    folder = SW/f'lake_fill_rule-{name}/seed{seed}/snapshots'
                    z = np.load(folder/f't{-age:+07.1f}.npz')['elevation_m'].astype(float)
                    valid = np.ones(G.size, bool)
                else:
                    z, valid = earth, ~ice_mask(G)
                for metric, v in [('raw', z), ('marine', marine_surface(z, G)[0])]:
                    rows.append(dict(arm=name, seed=seed, age=age, metric=metric, **lowlands(G, v, valid, area)))
    keys = ['total', 'largest', 'share', 'wet', 'high', 'both']
    print(keys)
    for metric in ['raw', 'marine']:
        def read(name):
            return np.array([[row[k] for k in keys] for row in rows
                             if row['metric'] == metric and row['arm'] == name])

        print(metric, 'Earth', read('earth').round(4))
        arms = []
        for name in ['linear', 'exact']:
            a = read(name).reshape(6, 9, -1)
            for seed, block in enumerate(a, 1001):
                key = 'window' if metric == 'raw' else 'window_marine'
                expected = geo['lake_fill_rule-'+name][f'seed{seed}'][key]['largest_low']
                np.testing.assert_allclose(block[:, 1].mean(), expected, atol=1e-7)
            arms.append(a)
            print(name, 'window', a.mean(axis=(0, 1)).round(4), 'present', a[:, -1].mean(axis=0).round(4))
        a, b = arms
        delta = (b-a).mean(axis=1)
        print('paired sd', delta.std(axis=0, ddof=1).round(4))
        amount = ((b[:, :, 0]-a[:, :, 0])*(a[:, :, 2]+b[:, :, 2])/2).mean(axis=1)
        fraction = ((b[:, :, 2]-a[:, :, 2])*(a[:, :, 0]+b[:, :, 0])/2).mean(axis=1)
        np.testing.assert_allclose(amount+fraction, delta[:, 1])
        print('amount and connectivity contribution', amount.mean(), fraction.mean())
        print('extra recoverable above baseline, wet high both', (delta[:, 3:]-delta[:, 1:2]).mean(0))
        print('largest by age, linear and exact', a.mean(0)[:, 1].round(2), b.mean(0)[:, 1].round(2))
    return rows


def historical(root, forced='forced'):
    """Read the same one-degree maps as the atlas, with physical distances for the inland mask."""
    g = grid(180)
    lat, lon = np.deg2rad(np.indices((180, 360)).reshape(2, -1)+.5)
    xyz = np.array([np.sin(lat)*np.cos(lon), np.sin(lat)*np.sin(lon), np.cos(lat)]).T
    dist = 6371.*np.arccos(np.clip(np.einsum('ij,ikj->ik', xyz, xyz[g.nbr]), -1., 1.))
    idx = equirect_nodes(G, 720)
    rows = []
    for age in LATE:
        paths = [snapshot(root/'historical', 0, age), root/forced/f'{age:03d}.npz']
        maps = [read_earth(age)]+[reduce_grid(np.load(p)['elevation_m'][idx], 4) for p in paths]
        for name, z in zip(['earth', 'free', 'prescribed'], maps, strict=True):
            z = z.ravel()
            for metric, v in [('raw', z), ('marine', marine_surface(z, g)[0])]:
                m = terrain(v.reshape(180, 360))
                land = v > 0
                far = land & (distance_to(~land, g.nbr, dist, 301.) >= 300.)
                inland = g.area[far].sum()
                rows.append(dict(arm=name, age=age, metric=metric, land=m['land_pct'], median=m['median_m'],
                                 above1km=m['above_1km_pct_land'], small=m['small_pct_land'], enclosed=m['enclosed'],
                                 far=100*inland/g.area[land].sum(), lowin=100*g.area[far & (v < 200)].sum()/inland,
                                 **lowlands(g, v, np.ones(len(v), bool), g.area/1e6)))
    for metric in ['raw', 'marine']:
        keys = list(rows[0])[3:]
        arr = np.array([[r[k] for k in keys] for r in rows if r['metric'] == metric]).reshape(9, 3, -1)
        err = arr[:, 1:]-arr[:, :1]
        print(metric, 'Earth free prescribed / shared sign high or low on N dates')
        for k, v, hi, lo in zip(keys, arr.mean(0).T, (err > 0).all(1).sum(0), (err < 0).all(1).sum(0)):
            print(k, *v.round(3), hi, lo)
    return rows


if __name__ == '__main__':
    import sys
    if len(sys.argv) == 1:
        data = native()
        dest = 'generated'
    else:
        data = historical(Path(sys.argv[1]), *sys.argv[2:])
        dest = Path(sys.argv[1]).name+'-'+(sys.argv[2] if len(sys.argv) > 2 else 'forced')
    Path(__file__).with_name(dest+'.json').write_text(json.dumps(data, allow_nan=False))
