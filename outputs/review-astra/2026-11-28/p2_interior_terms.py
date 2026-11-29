"""Review probe 2 (28 Nov): why the interior stands high. Land by distance from water (bands), the column's terms on
the planet (1-D Airy, no flexure: crust, sediment, densified root, lithosphere C, dynamic topography, sea level), and
Earth's crust (CRUST1.0 crystalline and sediment) in the same bands.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p2_interior_terms.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import DATA
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column
from planet_tectonics.lithosphere import elevation_term
from planet_tectonics.deep_crust import densified_mass

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
rm, rc = P['rho_mantle'], P['rho_crust']
BANDS = ((0, 150e3), (150e3, 400e3), (400e3, 800e3), (800e3, 9e9))


def wmed(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return v[o][np.searchsorted(c, .5*c[-1])]


def wmean(v, w):
    return float((v*w).sum()/w.sum())


lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
ez = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
ice = ice_mask(g)
land = ez > 0
dl = gl.distance_to(~land, g.nbr, g.dist, 3000e3)
print('Earth (ice out): band | share | z mean / p50 | crystalline crust mean km | sediment bulk mean m | Airy z of crust+sed (38 km at 300 m) mean')
for lo, hi in BANDS:
    m = land & ~ice & (dl >= lo) & (dl < hi)
    w = a[m]
    airy = 300+((T-S)[m]-38e3)*(rm-rc)/rm+S[m]*(1-2300/rm)
    print(f'  {lo/1e3:.0f}-{hi/1e3:.0f} km | {w.sum()/a[land & ~ice].sum():.2f} | {wmean(ez[m], w):.0f} / {wmed(ez[m], w):.0f} | '
          f'{wmean((T-S)[m], w)/1e3:.1f} | {wmean(S[m], w):.0f} | {wmean(airy, w):.0f}')

print('\nPlanet 0 Myr (therm_read-nearest), mean over seeds: band | share | z mean / p50 | crust km | sed bulk m | terms (m, mean): '
      'crust Airy | sediment | dense root | lithosphere C | dyn | -sea | sum | z - sum (flexure, water)')
acc = {b: [] for b in BANDS}
for sd in sorted(ARM.glob('seed*')):
    d = np.load(sd/'snapshots'/'t+0000.0.npz')
    z = d['elevation_m'].astype(float); cont = d['continental']; th = d['crust_thickness_m'].astype(float)
    sed = d['sediment_m'].astype(float); sea = float(d['sea_level_m'])
    sh, smd, _ = sediment_column(sed, cont, P)
    crust = P['cont_ref_elev_m']+(th-P['cont_ref_thick_m'])*(rm-rc)/rm
    sedt = sh-smd/rm
    dense = -densified_mass(th, smd, cont, P)/rm
    lith = elevation_term(d['lithosphere_age_myr'].astype(float), P)
    dyn = d['dynamic_topography_air_m'].astype(float)
    L = z > 0
    dd = gl.distance_to(~L, g.nbr, g.dist, 3000e3)
    for lo, hi in BANDS:
        m = L & cont & (dd >= lo) & (dd < hi)
        w = a[m]
        s = crust+sedt+dense+lith+dyn-sea
        acc[(lo, hi)].append([w.sum()/a[L].sum(), wmean(z[m], w), wmed(z[m], w), wmean(th[m], w)/1e3, wmean(sh[m], w),
                              wmean(crust[m], w), wmean(sedt[m], w), wmean(dense[m], w), wmean(lith[m], w),
                              wmean(dyn[m], w), -sea, wmean(s[m], w), wmean(z[m]-s[m], w)])
for b, v in acc.items():
    v = np.mean(v, 0)
    print(f'  {b[0]/1e3:.0f}-{b[1]/1e3:.0f} km | {v[0]:.2f} | {v[1]:.0f} / {v[2]:.0f} | {v[3]:.1f} | {v[4]:.0f} | '
          + ' | '.join(f'{x:+.0f}' for x in v[5:]))
