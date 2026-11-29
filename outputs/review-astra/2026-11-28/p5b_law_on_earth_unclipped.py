"""Review probe 5 (28 Nov): the planet's column law applied to Earth's own columns. Each n = 217 node of Earth's
continent (CRUST1.0 continental type, total >= 20 km, ice out): crystalline T - S at rho_crust with the 'pressure'
densification, CRUST1.0 sediment (bulk -> solid by the continental compaction law), Hoggard et al. 2020 SL2013sv L in
the Lamb frame's term; no dynamic topography, no flexure (1-D), dry (land nodes only). Predicted against ETOPO by
crust bin and by distance from water. If the law is Earth's, the residual is flat near 0 (or a constant: Earth's
dynamic topography mean over land).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p5_law_on_earth.py"""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import DATA
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column, _solid_thickness
from planet_tectonics.lithosphere import _hoggard_on, LAMB_REF_KM, LAMB_K_M_PER_KM, OCEANIC_TYPES
from planet_tectonics.deep_crust import densified_mass

import sys
UNCLIP = len(sys.argv) > 1
g = CubeSphere(217); a = g.area
rm, rc = P['rho_mantle'], P['rho_crust']
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
L = _hoggard_on(g, lat, lon, DATA)
z = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
cont = ~np.isin(tn, OCEANIC_TYPES) & (T >= 20e3) & ~ice_mask(g) & np.isfinite(L) & (z > 0)
Tc = T-S
solid = _solid_thickness(S, P['phi0_continent'], P['compaction_c_continent_per_km'])
sh, smd, _ = sediment_column(solid, np.ones(g.size, bool), P)
airy = P['cont_ref_elev_m']+(Tc-P['cont_ref_thick_m'])*(rm-rc)/rm
dense = -densified_mass(Tc, smd, np.ones(g.size, bool), P)/rm
cterm = -LAMB_K_M_PER_KM*((L if UNCLIP else np.clip(L, None, 177.74))-LAMB_REF_KM)
sedt = sh-smd/rm
pred = airy+dense+cterm+sedt
dl = gl.distance_to(z <= 0, g.nbr, g.dist, 3000e3)


def wm(v, m):
    return float((v[m]*a[m]).sum()/a[m].sum())


def wmed(v, m):
    vv, w = v[m], a[m]; o = np.argsort(vv); cc = np.cumsum(w[o]); return float(vv[o][np.searchsorted(cc, .5*cc[-1])])


print(f'Earth land on continental crust, ice out: mean ETOPO {wm(z, cont):.0f} m, mean predicted {wm(pred, cont):.0f} m')
print('crystalline km | share of this land | ETOPO mean / p50 | predicted mean / p50 | terms mean: Airy | dense | C (L km) | sediment | ETOPO - predicted mean')
for lo, hi in ((20, 25), (25, 30), (30, 35), (35, 40), (40, 45), (45, 55), (55, 80)):
    m = cont & (Tc >= lo*1e3) & (Tc < hi*1e3)
    if m.sum() < 20:
        continue
    print(f'{lo}-{hi} | {a[m].sum()/a[cont].sum():.3f} | {wm(z, m):.0f} / {wmed(z, m):.0f} | {wm(pred, m):.0f} / {wmed(pred, m):.0f} | '
          f'{wm(airy, m):.0f} | {wm(dense, m):+.0f} | {wm(cterm, m):+.0f} ({wm(L, m):.0f}) | {wm(sedt, m):+.0f} | {wm(z-pred, m):+.0f}')
print('distance from water | share | ETOPO mean / p50 | predicted mean / p50 | crystalline km | ETOPO - predicted mean')
for lo, hi in ((0, 150e3), (150e3, 400e3), (400e3, 800e3), (800e3, 9e9)):
    m = cont & (dl >= lo) & (dl < hi)
    print(f'{lo/1e3:.0f}-{hi/1e3:.0f} km | {a[m].sum()/a[cont].sum():.2f} | {wm(z, m):.0f} / {wmed(z, m):.0f} | {wm(pred, m):.0f} / {wmed(pred, m):.0f} | {wm(Tc, m)/1e3:.1f} | {wm(z-pred, m):+.0f}')
# without the Tibet/Andes-type orogens: types O, P, Q, R (orogens)
oro = np.isin(tn, ('O-', 'P-', 'Q-', 'R1', 'R2'))
m = cont & ~oro
print(f'without orogen types: ETOPO - predicted mean {wm(z-pred, m):+.0f}; on 40-45 km {wm(z-pred, m & (Tc >= 40e3) & (Tc < 45e3)):+.0f}; on 35-40 {wm(z-pred, m & (Tc >= 35e3) & (Tc < 40e3)):+.0f}')
