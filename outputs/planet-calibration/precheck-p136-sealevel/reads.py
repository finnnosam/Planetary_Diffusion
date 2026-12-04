"""Pass 136, Q1 / R2b: does reading the state change the trajectory? n, seed, threads, steps, reads per step, out.
Fingerprints only the physical state (world arrays, plate rasters and rotations, mantle flow, ledgers, sea level)
after every step, never through state(), so 0, 1 and 2 reads per step are comparable (compare with ../precheck-speed/
compare.py).
  python outputs/planet-calibration/precheck-p136-sealevel/reads.py 48 7 2 70 1 out.json"""
import sys, hashlib, json, time, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
n, seed, T, K, R = map(int, sys.argv[1:6])
out = sys.argv[6]
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim


def md5(a):
    return hashlib.md5(np.ascontiguousarray(a).tobytes()).hexdigest()


g = CubeSphere(n)
sim = PlateSim(g, seed=seed, t0=-250., params={'threads': T})
rows = []


def fp(s):
    r = {f'world.{k}': md5(v) for k, v in s.world.items() if isinstance(v, np.ndarray)}
    for pl in s.plates:
        for k, v in vars(pl).items():
            if isinstance(v, np.ndarray):
                r[f'plate{pl.id}.{k}'] = md5(v)
    if getattr(s, 'mantle', None) is not None and s.mantle.flow is not None:
        r['_flowH'] = md5(s.mantle.flow.H)
    r['_totals'] = hashlib.md5(json.dumps(s.erosion_totals, sort_keys=True, default=float).encode()).hexdigest()
    r['_events'] = len(s.events)
    r['_owner'] = md5(s.owner)
    return r


def rec(s):
    for _ in range(R):
        s.state()
    rows.append(fp(s))


t0 = time.perf_counter()
rec(sim)
sim.run(K, rec, 1)
json.dump({'seconds': time.perf_counter()-t0, 'rows': rows}, open(out, 'w'))
print('done', len(rows), f'{time.perf_counter()-t0:.1f} s')
