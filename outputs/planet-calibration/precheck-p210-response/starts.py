"""Ten steps on each development seed, with and without the power ceiling."""
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from activation import OUT, digest, water
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.preview_plates import DEVELOPMENT


def run(pair):
    seed, mode = pair
    g = CubeSphere(217)
    sim = PlateSim(g, seed=seed, params=dict(threads=2, flow_power=mode))
    rows = []
    for step in range(11):
        if step:
            sim.step()
        f = sim.mantle.flow
        r = f.record
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1.e-10)
        z = sim._surface[1]
        assert np.isfinite(z).all()
        rows.append(dict(step=step, sha=digest(sim.state()), peak=z.max(), water=water(sim),
                         rms=np.sqrt(np.average(f.h_air**2, weights=g.area)), raw=f.raw_power.tolist(),
                         deep_kg=r.mass[r.z >= f.z_cut].sum(), gain=f.scale.max()))
    return rows


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        pairs = [(seed, mode) for seed in DEVELOPMENT for mode in ('measured', 'bounded')]
        results = pool.map(run, pairs)
        for seed in DEVELOPMENT:
            a, b = next(results), next(results)
            (OUT/f'{seed}.json').write_text(json.dumps(dict(measured=a, bounded=b), allow_nan=False))
            first = next((i for i, x in enumerate(a) if x['rms'] > 0), len(a))
            assert all(a[i]['sha'] == b[i]['sha'] for i in range(first))
            assert max(x['peak'] for x in b) <= max(8850., max(x['peak'] for x in a))
            assert max(x['gain'] for x in b) <= 1.
            if first == len(a):
                print(seed, 'no deep load yet', flush=True)
                continue
            assert a[first]['raw'] == b[first]['raw'] and a[first]['deep_kg'] == b[first]['deep_kg']
            if a[first]['gain'] > 1.:
                assert b[first]['rms'] < a[first]['rms']
            print(seed, first, 'RMS first and end',
                  *(round(x['rms'], 2) for x in (a[first], b[first], a[-1], b[-1])), flush=True)
