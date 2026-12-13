"""Early mantle controls. The slab solver, volcanoes and wet loading keep running."""
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from scripts.earth_forced import drive, prescribe, restored, rotations
from scripts.earth_history import equirect_nodes, reduce_grid
from scripts.plate_origins import FIELDS, monitor
from planet_reviews.atlas_terrain import readings
from earth_trace import original_return, ROOT, OUT


@original_return()
def run(kind):
    sim, meta = restored(ROOT, None, True)
    m = sim.mantle
    base = m.air(sim.t)
    if kind == 'measured':
        m.air = m._measured_at
    elif kind == 'fixed':
        m.air = lambda t: base
    else:
        raise ValueError(kind)
    np.testing.assert_array_equal(m.air(sim.t), base)
    short = rotations(meta['initial_ids'])
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    idx = equirect_nodes(sim.g, 720)
    results = {}
    maps = {}
    for step in range(21):
        age = 250-step
        if 0 < step <= 10:
            expected = prescribe(sim, short[step-1])
            sim.step()
            np.testing.assert_allclose([p.Q for p in sim.plates], expected, atol=1e-8, rtol=0)
        elif step > 10:
            hosts, _ = drive(sim, hosts, ROOT/'stages', age+1)
        st = sim.state()
        if not step:
            with np.load(ROOT/'forced/250.npz') as d:
                for k in FIELDS:
                    np.testing.assert_array_equal(st[k], d[k])
        z = reduce_grid(st['elevation_m'][idx], 4)
        maps[str(age)] = z
        area = sim.g.area
        c = st['continental']
        results[age] = dict(**monitor(sim, st), **readings(z), sea=float(st['sea_level_m']),
                            air_change_m=np.sqrt(np.average((m.air(sim.t)-base)**2, weights=area)),
                            submerged=100*np.average(st['elevation_m'][c] <= 0, weights=area[c]))
        print(kind, age, round(results[age]['raw']['median_m']), flush=True)
    np.savez_compressed(OUT/f'{kind}.npz', **maps)
    return results


def compare(results):
    atlas = json.loads((ROOT/'comparison/metrics.json').read_text())['terrain']['1']
    for t in (240, 230):
        ref, free, forced = [r['raw'] for r in atlas[str(t)]]
        for key, row in [('Earth', ref), ('free', free), ('forced', forced),
                         *((k, data[t]['raw']) for k, data in results.items())]:
            print(t, key, *(round(row[k], 2) for k in ('land_pct', 'median_m', 'above_1km_pct_land', 'enclosed')))


if __name__ == '__main__':
    names = ('measured', 'fixed')
    with ProcessPoolExecutor(2) as pool:
        results = dict(zip(names, pool.map(run, names)))
    (OUT/'early.json').write_text(json.dumps(results, allow_nan=False, indent=2))
    compare(results)
