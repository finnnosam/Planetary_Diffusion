"""Frozen n=217 sediment reranking. Run with PYTHONPATH=."""
import json
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import readings, reduce_grid
from planet_tectonics.plates import PlateSim
from planet_tectonics.start import start_sediment
from scripts.earth_history import read_earth
from scripts.earth_drift import REFERENCE, SEEDS, snapshot
from scripts.historical_start import historical
from scripts.plate_origins import ROOT


def check(sim, index, arm, member):
    g, w = sim.g, sim.world
    c, cover = w['cont'], w['sed']
    a = g.area[c]
    sim.sea_level = sim.loading_sea_level
    z = sim.surface()[0]
    with np.load(snapshot(arm, member, 250)) as f:
        np.testing.assert_array_equal(z.astype('f'), f['elevation_m'])
    bare = sim.surface(sed=np.where(c, 0., cover))[0]
    alt = cover.copy()
    alt[c] = start_sediment(w['thick'][c], a, g.xyz, c, np.random.default_rng([sim.seed, 9]), sim.p,
                           bare=bare[c])
    result = {}
    for key, sed in [('old', cover), ('bare', alt)]:
        v, _, level = sim.surface(sed=sed)
        m = reduce_grid(v.astype('f')[index], 4)
        result[key] = dict(cover_km3=a@sed[c]/1e9, peak_m=v.max(), level_m=level,
                           **{str(k): readings(reduce_grid(m, k)) for k in (1, 3)})
        row = result[key]['1']['raw']
        print(member, key, *(round(row[k], 2) for k in ('land_pct', 'median_m', 'above_1km_pct_land',
              'dry_step_m', 'enclosed', 'small_pct_land')), round(v.max()), round(a@sed[c]/1e9))
    return result


if __name__ == '__main__':
    out = OUTPUTS/'earth-checks-172'
    out.mkdir(exist_ok=True)
    g = CubeSphere(217)
    index = equirect_nodes(g, 720)
    sim, _ = historical(ROOT/'initial.npz', 0)
    c = sim.world['cont']
    lat = (90-np.degrees(np.arcsin(g.xyz[:, 2]))).astype(int).clip(0, 179)
    lon = (180+np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))).astype(int)%360
    ref = read_earth(250)[lat, lon]
    for mask in (ref > 0, ref > 1000, ref > -200, ref < -2000):
        print('globe share', g.area[mask].sum()/g.area.sum(), 'in continental mask',
              g.area[mask & c].sum()/g.area[mask].sum(), 'fraction of continent', g.area[mask & c].sum()/g.area[c].sum())
    rows = {'historical': check(sim, index, ROOT/'historical', 0)}
    del sim
    for seed in SEEDS:
        rows[str(seed)] = check(PlateSim(g, seed=seed, params={'threads': 2}), index, REFERENCE, seed)
    (out/'bare.json').write_text(json.dumps(rows, indent=2, allow_nan=False))
