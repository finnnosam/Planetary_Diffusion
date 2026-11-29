"""Review probe 12 (28 Nov, revised the same day): the geography measures with inland depressions read as lakes at
their spill level, on Earth and on the planet alike. The review counts every node below sea level as water; a closed
pit 17 m deep inside 130 m plains is then a one-cell sea. Here each surface's inland depressions are filled to their
spill level (priority flood from the ocean connected to the deep sea, z < -1,500 m), so a depression whose spill point
stands above sea level reads as a lake surface (land); depressions spilling below sea level stay water. ETOPO 2022
carries some large lakes' bathymetry (Superior, Baikal, Caspian) and others' surfaces (Tanganyika), so Earth is filled
by the same rule (the first version of this probe read Earth raw: an unfair comparison, corrected here).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p12_lake_convention.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_reviews.geography import Geo
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217)
geo = Geo(g)
SHOW = ('land', 'holes', 'islands', 'crossings', 'dry4', 'lowflat4', 'far300', 'low_far300', 'far300_sea', 'low_far300_sea', 'coast_step')


def filled(z):
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    lake = (~ocean) & (z <= 0) & (zf > 0)
    return np.where(lake, zf, z), lake


ez = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(np.float64)
egeo = Geo(g, ~ice_mask(g))
ezf, elake = filled(ez)
e_raw, e_fil = egeo.measures(ez), egeo.measures(ezf)
raw, fil, lake_area = [], [], []
for sd in sorted(ARM.glob('seed*')):
    z = np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(np.float64)
    zz, lake = filled(z)
    lake_area.append(g.area[lake].sum()/g.area.sum())
    raw.append(geo.measures(z)); fil.append(geo.measures(zz))
print('measure | Earth raw | Earth, depressions filled | planet raw (mean of six seeds, 0 Myr) | planet, depressions filled')
for k in SHOW:
    print(f"{k} | {e_raw[k]:.4g} | {e_fil[k]:.4g} | {np.mean([r[k] for r in raw]):.4g} | {np.mean([r[k] for r in fil]):.4g}")
print(f'nodes turned to lake surface: Earth {100*g.area[elake].sum()/g.area.sum():.2f}%, planet {100*np.mean(lake_area):.2f}% of the globe')
