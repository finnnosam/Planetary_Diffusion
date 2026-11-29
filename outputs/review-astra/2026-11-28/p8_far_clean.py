"""Review probe 8 (28 Nov): how much of the interior shortfall (land >= 300 km from water, geography's far300) is the
one-cell holes and the ragged coast. far300 and the land's median distance to water on the raw mask, without
one-cell holes and islands, and with the majority-smoothed mask (one pass), planet 0 Myr against Earth (ice out).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p8_far_clean.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


def clean(land):
    return (land | (~land & land[nb].all(1))) & ~(land & (~land[nb]).all(1))


def smooth(land):
    return (land[nb].sum(1)+land) >= 5


def far(land, valid, z):
    coast_w = ~land & land[nb].any(1)
    d = gl.distance_to(coast_w, g.nbr, g.dist, 1500e3)
    L = land & valid
    f = L & (d >= 300e3)
    low = 100*a[f & (z < 200)].sum()/a[f].sum()
    return 100*a[f].sum()/a[L].sum(), np.median(d[L])/1e3, low


def row(name, z, valid):
    land = z > 0
    r = [far(m, valid, z) for m in (land, clean(land), smooth(land))]
    print(f'{name} | ' + ' | '.join(f'far300 {x[0]:.1f}%, land dist p50 {x[1]:.0f} km, low among far {x[2]:.1f}%' for x in r))


print('mask: raw | no one-cell holes/islands | majority x1')
row('Earth', np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float), ~ice_mask(g))
for sd in sorted(ARM.glob('seed*')):
    row(sd.name, np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float), np.ones(g.size, bool))
