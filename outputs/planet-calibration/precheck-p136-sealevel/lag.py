"""Pass 136, R3 (diagnostic): how far the committed map is from a self-consistent sea level. Grid 217, seed 9999,
60 steps, threads 2 (the identity run's state). After every step, one more solve read purely (surface(): loads by the
committed level) against the committed map: level change and land-water area flipped. After the last step, ten
further committed solves on the frozen state. Also the committed map's water residual (m^3).
  python outputs/planet-calibration/precheck-p136-sealevel/lag.py 217 9999 60 lag.json"""
import sys, json, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
n, seed, K = map(int, sys.argv[1:4])
out = sys.argv[4]
g = CubeSphere(n)
a = g.area
sim = PlateSim(g, seed=seed, t0=-250., params={'threads': 2})
V = sim.p['water_volume_km3']*1e9


def residual(z):
    return float((np.clip(-z, 0., None)*a).sum()-V)


steps = []
for k in range(K):
    sim.step()
    _, z, _ = sim._surface
    s = sim.sea_level
    z1, _, s1 = sim.surface()
    flip = float(a[(z > 0) != (z1 > 0)].sum()/1e6)
    steps.append({'t': sim.t, 'sea_level_m': s, 'next_dlevel_m': s1-s, 'next_flip_km2': flip,
                  'rms_dz_m': float(np.sqrt(np.average((z1-z)**2, weights=a))), 'max_dz_m': float(np.abs(z1-z).max()),
                  'residual_m3': residual(z)})
    if (k+1) % 10 == 0:
        print(steps[-1], flush=True)
iters = []
z_prev = sim._surface[1]
for i in range(10):
    s0 = sim.sea_level
    sim.commit_surface()
    z = sim._surface[1]
    iters.append({'iterate': i+1, 'level_m': sim.sea_level, 'dlevel_m': sim.sea_level-s0,
                  'flip_km2': float(a[(z > 0) != (z_prev > 0)].sum()/1e6), 'residual_m3': residual(z)})
    print(iters[-1], flush=True)
    z_prev = z
json.dump({'steps': steps, 'iterates': iters}, open(out, 'w'), indent=1)
