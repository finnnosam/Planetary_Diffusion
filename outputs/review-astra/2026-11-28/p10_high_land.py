"""Review probe 10 (28 Nov): mountains and plateaus. Share of land above 1, 2, 3, 4 km; the top 1% of land's height; high
land's shape (share of land above 2 km that sits in broad plateaus: the node and its two-ring all above 2 km); planet
0 Myr and the window mean (-40 ... 0 Myr) against Earth (ice out).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p10_high_land.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


def m(z, valid):
    L = (z > 0) & valid; aL = a[L].sum()
    out = [100*a[L & (z > h)].sum()/aL for h in (1000, 2000, 3000, 4000)]
    zz = z[L]; w = a[L]; o = np.argsort(zz); c = np.cumsum(w[o])/w.sum()
    out.append(zz[o][np.searchsorted(c, .99)])
    lo = z.copy()
    for _ in range(2):
        lo = lo[nb].min(1)
    hi2 = L & (z > 2000)
    out.append(100*a[hi2 & (lo > 2000)].sum()/max(a[hi2].sum(), 1))
    return out


H = 'land >1 km % | >2 km % | >3 km % | >4 km % | land p99 m | share of >2 km land in 2-ring plateaus %'
print(H)
r = m(np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float), ~ice_mask(g))
print('Earth | ' + ' | '.join(f'{x:.2f}' for x in r))
allr = []
for sd in sorted(ARM.glob('seed*')):
    fs = sorted(f for f in (sd/'snapshots').glob('t*.npz') if -40.1 <= float(f.name[1:7]) <= 0.1)
    rr = np.mean([m(np.load(f)['elevation_m'].astype(float), np.ones(g.size, bool)) for f in fs], 0)
    allr.append(rr)
    print(f'{sd.name} window | ' + ' | '.join(f'{x:.2f}' for x in rr))
print('planet mean | ' + ' | '.join(f'{x:.2f}' for x in np.mean(allr, 0)))
