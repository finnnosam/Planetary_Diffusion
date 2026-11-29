"""Review probe 3 (28 Nov): elevation by total crust thickness (crystalline + sediment bulk, CRUST1.0's sum) on the
planet's continental crust at 0 Myr against Earth's (earth-crust-elevation-n217.json: CRUST1.0 x ETOPO, ice out); and
the same for the interior (>= 400 km from water) only.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p3_column_law.py"""
import json
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
E = json.load(open('outputs/planet-reference/earth-crust-elevation-n217.json'))['bins']
rows = {tuple(b['T_km']): [] for b in E}
rows_in = {tuple(b['T_km']): [] for b in E}
area = {tuple(b['T_km']): [] for b in E}


def q(v, w, qs=(.25, .5, .75)):
    o = np.argsort(v); c = np.cumsum(w[o])/w.sum()
    return [v[o][min(np.searchsorted(c, x), v.size-1)] for x in qs]


for sd in sorted(ARM.glob('seed*')):
    d = np.load(sd/'snapshots'/'t+0000.0.npz')
    z = d['elevation_m'].astype(float); cont = d['continental']; th = d['crust_thickness_m'].astype(float)
    sh = sediment_column(d['sediment_m'].astype(float), cont, P)[0]
    tot = (th+sh)/1e3
    dd = gl.distance_to(z <= 0, g.nbr, g.dist, 1000e3)
    for b in E:
        lo, hi = b['T_km']
        m = cont & (tot >= lo) & (tot < hi)
        area[(lo, hi)].append(a[m].sum()/a.sum())
        if m.sum() > 20:
            rows[(lo, hi)].append(q(z[m], a[m]))
        mi = m & (dd >= 400e3)
        if mi.sum() > 20:
            rows_in[(lo, hi)].append(q(z[mi], a[mi]))
print('total crust km | Earth area share, p25/50/75 m | planet area share, p25/50/75 m (mean over seeds) | planet interior >= 400 km from water p25/50/75')
for b in E:
    k = tuple(b['T_km'])
    pr = np.mean(rows[k], 0) if rows[k] else [np.nan]*3
    pi = np.mean(rows_in[k], 0) if rows_in[k] else [np.nan]*3
    print(f"{k[0]}-{k[1]} | {b['area_frac']:.3f}, {' / '.join(f'{x:.0f}' for x in b['earth_z_p25_p50_p75_m'])} | "
          f"{np.mean(area[k]):.3f}, {' / '.join(f'{x:.0f}' for x in pr)} | {' / '.join(f'{x:.0f}' for x in pi)} (n seeds {len(rows_in[k])})")
