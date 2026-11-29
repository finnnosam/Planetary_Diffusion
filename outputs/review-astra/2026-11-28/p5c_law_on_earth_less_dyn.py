"""Review probe 5c (28 Nov): p5's law-on-Earth residual with Earth's measured residual topography taken out of ETOPO.
Earth's field: VD2020's posterior mean, l 1-30, air-loaded (x 2300/3300), read with pass 101's reader (as pass 103's
earth_cont_corr.py). ETOPO minus the field against the model's column law on CRUST1.0 + Hoggard L (clipped at the
frame's top 177.74 km as the model, and unclipped), by crystalline crust bin and by distance from water. What remains
is the law's own error by thickness (plus flexure and CRUST1.0's errors).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p5c_law_on_earth_less_dyn.py"""
import sys
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import DATA
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics import mantle_flow as mf
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column, _solid_thickness
from planet_tectonics.lithosphere import _hoggard_on, LAMB_REF_KM, LAMB_K_M_PER_KM, OCEANIC_TYPES
from planet_tectonics.deep_crust import densified_mass
sys.path.insert(0, str(Path('outputs/planet-calibration/precheck-p101-degree').resolve()))
from earth_degree_corr import vd2020_alm, LMAX

g = CubeSphere(217); a = g.area
rm, rc = P['rho_mantle'], P['rho_crust']
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
L = _hoggard_on(g, lat, lon, DATA)
z = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
dyn = mf.synthesis(vd2020_alm(False, True), LMAX, g.xyz)*2300./3300.
cont = ~np.isin(tn, OCEANIC_TYPES) & (T >= 20e3) & ~ice_mask(g) & np.isfinite(L) & (z > 0)
Tc = T-S
solid = _solid_thickness(S, P['phi0_continent'], P['compaction_c_continent_per_km'])
sh, smd, _ = sediment_column(solid, np.ones(g.size, bool), P)
base = P['cont_ref_elev_m']+(Tc-P['cont_ref_thick_m'])*(rm-rc)/rm-densified_mass(Tc, smd, np.ones(g.size, bool), P)/rm+sh-smd/rm
pc = base-LAMB_K_M_PER_KM*(np.clip(L, None, 177.74)-LAMB_REF_KM)
pu = base-LAMB_K_M_PER_KM*(L-LAMB_REF_KM)
zd = z-dyn
dl = gl.distance_to(z <= 0, g.nbr, g.dist, 3000e3)


def wm(v, m):
    return float((v[m]*a[m]).sum()/a[m].sum())


def wmed(v, m):
    vv, w = v[m], a[m]; o = np.argsort(vv); cc = np.cumsum(w[o]); return float(vv[o][np.searchsorted(cc, .5*cc[-1])])


print(f'Earth field on this land: mean {wm(dyn, cont):+.0f} m')
print('crystalline km | share | field mean | (ETOPO - field) - law, clipped L: mean / p50 | unclipped L: mean / p50')
for lo, hi in ((20, 25), (25, 30), (30, 35), (35, 40), (40, 45), (45, 55), (55, 80)):
    m = cont & (Tc >= lo*1e3) & (Tc < hi*1e3)
    print(f'{lo}-{hi} | {a[m].sum()/a[cont].sum():.3f} | {wm(dyn, m):+.0f} | {wm(zd-pc, m):+.0f} / {wmed(zd-pc, m):+.0f} | {wm(zd-pu, m):+.0f} / {wmed(zd-pu, m):+.0f}')
print('distance from water | field mean | ETOPO-field p50 | law p50 clipped / unclipped | residual mean clipped / unclipped')
for lo, hi in ((0, 150e3), (150e3, 400e3), (400e3, 800e3), (800e3, 9e9)):
    m = cont & (dl >= lo) & (dl < hi)
    print(f'{lo/1e3:.0f}-{hi/1e3:.0f} km | {wm(dyn, m):+.0f} | {wmed(zd, m):.0f} | {wmed(pc, m):.0f} / {wmed(pu, m):.0f} | {wm(zd-pc, m):+.0f} / {wm(zd-pu, m):+.0f}')


def q(v, m, qs=(.1, .25, .5, .75, .9)):
    vv, w = v[m], a[m]; o = np.argsort(vv); cc = np.cumsum(w[o])/w.sum()
    return [float(vv[o][min(np.searchsorted(cc, x), vv.size-1)]) for x in qs]


print('\nthe spread on Earth\'s own columns (continental land, ice out): p10 / p25 / p50 / p75 / p90, and p75 - p25')
for name, v in (('ETOPO - field', zd), ('law, clipped L', pc), ('law, unclipped L', pu)):
    x = q(v, cont)
    print(f'{name} | ' + ' / '.join(f'{y:.0f}' for y in x) + f' | IQR {x[3]-x[1]:.0f}')
