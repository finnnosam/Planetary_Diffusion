"""Review probe 4 (28 Nov): the planet's column terms by crust thickness (crystalline, km) on continental crust at
0 Myr, means over seeds: lithosphere L and its term, densified root, dynamic topography, sediment, and the residual
of elevation above the plain Airy line. Earth's seismic L by crust bin from the lithosphere module's text
(97 / 97 / 107 / 143 / 158 / 157 km on 20-25 ... 45-55 km; precheck-p81-ltlink/earth_join.txt).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p4_column_terms.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column
from planet_tectonics.lithosphere import elevation_term, thickness_km
from planet_tectonics.deep_crust import densified_mass

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area
rm, rc = P['rho_mantle'], P['rho_crust']
B = ((20, 25), (25, 30), (30, 35), (35, 40), (40, 45), (45, 55), (55, 65), (65, 90))
acc = {b: [] for b in B}
for sd in sorted(ARM.glob('seed*')):
    d = np.load(sd/'snapshots'/'t+0000.0.npz')
    z = d['elevation_m'].astype(float); cont = d['continental']; th = d['crust_thickness_m'].astype(float)
    sed = d['sediment_m'].astype(float); sea = float(d['sea_level_m'])
    sh, smd, _ = sediment_column(sed, cont, P)
    age = d['lithosphere_age_myr'].astype(float)
    L = thickness_km(np.nan_to_num(age), P)
    lt = elevation_term(age, P)
    dense = -densified_mass(th, smd, cont, P)/rm
    dyn = d['dynamic_topography_air_m'].astype(float)
    airy = P['cont_ref_elev_m']+(th-P['cont_ref_thick_m'])*(rm-rc)/rm
    for lo, hi in B:
        m = cont & (th >= lo*1e3) & (th < hi*1e3) & (z > 0)
        w = a[m]
        if w.sum() == 0:
            continue
        f = lambda v: float((v[m]*w).sum()/w.sum())
        acc[(lo, hi)].append([w.sum()/a.sum(), f(z), f(airy-sea), f(L), f(lt), f(dense), f(dyn), f(sh-smd/rm),
                              f(z-(airy-sea)-lt-dense-dyn-(sh-smd/rm)), f(np.nan_to_num(age))])
print('crystalline crust km (land only) | surface share | z mean | plain Airy-sea | L km | C term | dense root | dyn | sediment | rest (flexure) | lith age Myr')
for b, v in acc.items():
    if not v:
        continue
    v = np.mean(v, 0)
    print(f'{b[0]}-{b[1]} | {v[0]:.3f} | {v[1]:.0f} | {v[2]:.0f} | {v[3]:.0f} | {v[4]:+.0f} | {v[5]:+.0f} | {v[6]:+.0f} | {v[7]:+.0f} | {v[8]:+.0f} | {v[9]:.0f}')
