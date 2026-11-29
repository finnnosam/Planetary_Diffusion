"""Review probe 13 (28 Nov): closed depressions on land at 46 km, Earth against the planet (0 Myr). Priority flood from
the ocean connected to the deep sea (z < -1,500 m); a land-side node is in a closed depression where the filled surface
stands above it by > 1 m. Counts: area share of the continent's surface (above -200 m, not the connected ocean) in
depressions, the number of single-node pits (all eight neighbours higher), and how many of each lie below sea level.
ETOPO 2022 carries the bathymetry of some large lakes (Superior -17 m, Baikal -370 m, Caspian -591 m at their nodes)
and the surfaces of others (Tanganyika 825 m), so Earth's count includes real lake basins.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p13_closed_pits.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


def pits(z, valid):
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    side = ~ocean & valid & (z > -200)
    dep = side & (zf-z > 1.)
    single = side & (z < z[nb].min(1))
    landarea = a[side].sum()
    return (100*a[dep].sum()/landarea, 100*a[dep & (z <= 0)].sum()/landarea, int(single.sum()), int((single & (z <= 0)).sum()),
            float(np.median((zf-z)[dep])) if dep.any() else 0.)


print('surface | depression area % of land side | of it below sea % | single-node pits | of them below sea | median depression depth m')
e = pits(np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float), ~ice_mask(g))
print('Earth | ' + ' | '.join(f'{x:.2f}' if isinstance(x, float) else str(x) for x in e))
for sd in sorted(ARM.glob('seed*')):
    r = pits(np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float), np.ones(g.size, bool))
    print(f'{sd.name} | ' + ' | '.join(f'{x:.2f}' if isinstance(x, float) else str(x) for x in r))
