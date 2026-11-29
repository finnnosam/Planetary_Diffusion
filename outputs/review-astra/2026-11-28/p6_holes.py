"""Review probe 6 (28 Nov): what the one-cell holes and islands are. At 0 Myr per seed: hole nodes (water, all eight
neighbours land) by crust type, depth below sea, the neighbours' height, crust thickness and sediment against the
neighbours' mean, plate boundary or not; islands (land, all neighbours water) by crust type, height, boundary.
Persistence: share of 0 Myr holes that were also holes (same world node) at -5 Myr. Earth's for scale.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p6_holes.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


def holes_islands(z):
    land = z > 0
    return (~land & land[nb].all(1)), (land & (~land[nb]).all(1))


ez = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
h, i = holes_islands(ez)
print(f'Earth: holes {h.sum()} depth p50 {np.median(ez[h]):.0f} m; islands {i.sum()} height p50 {np.median(ez[i]):.0f} m')
for sd in sorted(ARM.glob('seed*')):
    d = np.load(sd/'snapshots'/'t+0000.0.npz'); d5 = np.load(sd/'snapshots'/'t-0005.0.npz')
    z = d['elevation_m'].astype(float); cont = d['continental']; th = d['crust_thickness_m'].astype(float)
    sh = sediment_column(d['sediment_m'].astype(float), cont, P)[0]
    bt = d['boundary_type']; pid = d['plate_id']
    near_b = (bt[nb] != 0).any(1) | (bt != 0) | (pid[nb] != pid[:, None]).any(1)
    h, i = holes_islands(z)
    h5, i5 = holes_islands(d5['elevation_m'].astype(float))
    nbz = z[nb].mean(1); nbth = th[nb].mean(1); nbsh = sh[nb].mean(1)
    hc = h & cont
    print(f"{sd.name}: holes {h.sum()} (continental {hc.sum()}, at a boundary {(h & near_b).sum()}), depth p50 {np.median(z[h]):.0f} p90 {np.percentile(z[h], 10):.0f} m, "
          f"neighbours p50 {np.median(nbz[h]):.0f} m; crust - neighbours p50 {np.median((th-nbth)[hc])/1e3:+.1f} km, sed bulk - neighbours p50 {np.median((sh-nbsh)[hc]):+.0f} m; "
          f"also a hole 5 Myr before {np.mean(h5[h]):.2f}")
    ic = i & cont
    print(f"      islands {i.sum()} (continental {ic.sum()}, oceanic thick>10 km {(i & ~cont & (th > 10e3)).sum()}, at a boundary {(i & near_b).sum()}), height p50 {np.median(z[i]):.0f} m, "
          f"neighbours p50 {np.median(nbz[i]):.0f} m; also an island 5 Myr before {np.mean(i5[i]):.2f}")
    # where: the hole's neighbourhood land height class
    print(f"      holes with neighbours mean < 300 m: {np.mean(nbz[h] < 300):.2f}; hole depth > -50 m: {np.mean(z[h] > -50):.2f}; islands < 100 m: {np.mean(z[i] < 100):.2f}")
