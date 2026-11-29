"""Review probe 11 (28 Nov): the crust under the interior. Land >= 400 km from water: share of it by crystalline crust
thickness bin, and the elevation p50 in each, planet 0 Myr (mean over seeds) against Earth (CRUST1.0 crystalline, ETOPO,
ice out).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p11_interior_crust.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import DATA
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
B = ((0, 30), (30, 35), (35, 40), (40, 45), (45, 50), (50, 55), (55, 90))
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3


def wmed(v, w):
    o = np.argsort(v); cc = np.cumsum(w[o]); return v[o][np.searchsorted(cc, .5*cc[-1])]


def table(z, tc, valid):
    land = z > 0
    d = gl.distance_to(~land, g.nbr, g.dist, 1000e3)
    m0 = land & valid & (d >= 400e3)
    out = []
    for lo, hi in B:
        m = m0 & (tc >= lo*1e3) & (tc < hi*1e3)
        out.append((a[m].sum()/a[m0].sum(), wmed(z[m], a[m]) if m.sum() > 5 else np.nan))
    return out


ez = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
e = table(ez, T-S, ~ice_mask(g))
P = np.mean([table(np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float),
                   np.load(sd/'snapshots'/'t+0000.0.npz')['crust_thickness_m'].astype(float), np.ones(g.size, bool))
             for sd in sorted(ARM.glob('seed*'))], 0)
print('crystalline km | Earth interior share, z p50 | planet interior share, z p50')
for (lo, hi), x, y in zip(B, e, P):
    print(f'{lo}-{hi} | {x[0]:.3f}, {x[1]:.0f} | {y[0]:.3f}, {y[1]:.0f}')
