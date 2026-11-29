"""Pass 121 (rule.md): forearc erosion, arc addition, ocean consumption and the back-arc on a common footing with Earth.
Run from the repo root. Planet: today's default (development seeds), stats.json series (cumulative ledgers every Myr;
erosion_totals_km3 values are 1e9 x the key's unit) and pass 120's whole-run rule rates; snapshots for the thin-crust
profile. Earth: Bird 2003 (PB2002 SUB steps), CRUST1.0, the STATE scorecard's floor production."""
import json
from pathlib import Path
import numpy as np
from planet_grid import fields
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics import lithosphere as lt
from planet_earth.reference import ice_mask
from planet_earth.bird import read_dbf, xyz_from_lonlat

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
P120 = Path('outputs/planet-calibration/precheck-p120-subduction/runs')
SEEDS = range(1001, 1007)
SUB = 2
g = CubeSphere(217); a = g.area
BANDS = [(200, 1500), (1500, 1e9)]


def excess(whole, thin, dsub):
    sh = [a[whole & thin & (dsub >= lo) & (dsub < hi)].sum()/max(a[whole & (dsub >= lo) & (dsub < hi)].sum(), 1.) for lo, hi in BANDS]
    return sh[0], sh[1], sh[0]-sh[1]


# ---- Earth
s = read_dbf(DATA/'tectonicplates-master'/'PB2002_steps.dbf')
sub = s['STEPCLASS'] == 'SUB'
L_earth = float(s['STEPLENGTH'][sub].sum())
v_earth = float(np.average(-s['VELOCITYDI'][sub], weights=s['STEPLENGTH'][sub]))
C_earth = 3.37e6/L_earth
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
whole_e = ~np.isin(tn, lt.OCEANIC_TYPES) & (T >= 20) & ~ice_mask(g)
mid = xyz_from_lonlat(.5*(s['STARTLONG']+s['FINALLONG']), .5*(s['STARTLAT']+s['FINALLAT']))
m = np.zeros(g.size, bool); m[fields.nearest_nodes(g, mid[sub])] = True
dsub_e = gl.distance_to(m, g.nbr, g.dist)/1e3
B2e = excess(whole_e, T < 30, dsub_e)
print(f'Earth: subduction length (PB2002 SUB steps) {L_earth:,.0f} km, mean convergence {v_earth:.1f} mm/yr; '
      f'consumption per km of trench C {C_earth:.1f} km2/km/Myr (3.37 km2/yr production)')
print(f'Earth thin share (20-30 km) of continent: 200-1,500 km of subduction {B2e[0]:.3f}, beyond {B2e[1]:.3f}; excess {B2e[2]:.3f}')

# ---- planet
rows = []
for sd in SEEDS:
    S = json.loads((ARM/f'seed{sd}'/'stats.json').read_text())['series']
    E0, Ew, E1 = S[0]['erosion_totals_km3'], next(x for x in S if x['time_myr'] >= -40-1e-6)['erosion_totals_km3'], S[-1]['erosion_totals_km3']
    nst, nw = S[-1]['time_myr']-S[0]['time_myr'], S[-1]['time_myr']-(-40.)
    d = lambda k, A, B, n: (B.get(k, 0.)-A.get(k, 0.))*1e9/n          # per step (Myr), base units
    Lc, Lall = d('overriding_cont_trench_m', E0, E1, nst)/1e3, d('overriding_trench_m', E0, E1, nst)/1e3
    Lcw = d('overriding_cont_trench_m', Ew, E1, nw)/1e3
    cons = d('trench_flux_routed_m2', E0, E1, nst)/1e6                 # km2 per Myr
    R = json.loads((P120/f'crust_{sd}_250.json').read_text())['rates_cont_m3']
    F1 = -R['forearc_erosion']/1e9/nst/Lc                             # km3 per km per Myr
    A1 = R['arc_cont']/1e9/nst/Lc
    BX = -R['backarc_ext']/1e9/nst/Lc
    ext5 = (E1['overriding_cont_extending5_m']-Ew['overriding_cont_extending5_m'])/max(E1['overriding_cont_trench_m']-Ew['overriding_cont_trench_m'], 1e-30)
    sh5 = (E1['overriding_cont_shortening5_m']-Ew['overriding_cont_shortening5_m'])/max(E1['overriding_cont_trench_m']-Ew['overriding_cont_trench_m'], 1e-30)
    b2 = []
    for f in sorted((ARM/f'seed{sd}'/'snapshots').glob('t*.npz')):
        q = np.load(f)
        if float(q['time_myr']) < -40.5:
            continue
        tot = (q['crust_thickness_m']+q['sediment_m'])/1e3
        whole = q['continental'].astype(bool) & (tot >= 20)
        ds = gl.distance_to(q['boundary_type'] == SUB, g.nbr, g.dist)/1e3
        b2.append(excess(whole, tot < 30, ds))
    b2 = np.mean(b2, 0)
    rows.append(dict(seed=sd, Lc=Lc, Lall=Lall, Lcw=Lcw, C=cons/Lall, F1=F1, A1=A1, BX=BX, ext5=ext5, sh5=sh5,
                     band=b2[0], beyond=b2[1], exc=b2[2]))
    print(sd, {k: round(v, 3) for k, v in rows[-1].items()})
K = ['Lc', 'Lall', 'Lcw', 'C', 'F1', 'A1', 'BX', 'ext5', 'sh5', 'band', 'beyond', 'exc']
M = {k: (np.mean([r[k] for r in rows]), np.std([r[k] for r in rows], ddof=1)) for k in K}
print('\nsix-seed mean (sd)')
for k in K:
    print(f'  {k:6} {M[k][0]:10.3f} ({M[k][1]:.3f})')
print(f'\nF1 forearc erosion {M["F1"][0]:.1f} km3/km/Myr against Earth 25-50; A1 arc addition {M["A1"][0]:.1f} against ~40; '
      f'back-arc thinning {M["BX"][0]:.1f}')
print(f'C consumption per km of overriding trench {M["C"][0]:.1f} against Earth {C_earth:.1f}: ratio {M["C"][0]/C_earth:.2f}; '
      f'F1 / 50 = {M["F1"][0]/50:.2f}')
print(f'overriding trench, all {M["Lall"][0]:,.0f} km against Earth subduction {L_earth:,.0f}; continental share {M["Lc"][0]/M["Lall"][0]:.2f} (Earth transects 0.76)')
print(f'B1 extending > 5 mm/yr {M["ext5"][0]:.3f} (Earth 0.11), shortening > 5 {M["sh5"][0]:.3f} (Earth 0.21)')
print(f'B2 thin excess in 200-1,500 km: planet {M["exc"][0]:.3f} (band {M["band"][0]:.3f}, beyond {M["beyond"][0]:.3f}) against Earth {B2e[2]:.3f}: ratio {M["exc"][0]/B2e[2]:.2f}')
