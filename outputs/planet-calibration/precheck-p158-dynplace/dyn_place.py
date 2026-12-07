"""Pass 158 (journal 218): the model's dynamic topography under its continents, by part, against Holdt et al. 2022 on
Earth's, on height-selected far land and on a crust-defined interior. Rule: rule.md (written before this ran).
  python dyn_place.py <arm dir>"""
import sys, glob
from pathlib import Path
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback',
                                              'outputs/planet-calibration/precheck-p101-degree']
import numpy as np
import common as C
from planet_landscape import graph_landscape as gl
from planet_tectonics import mantle_flow as mf
from planet_tectonics import plates as PL
from planet_grid.paths import DATA
from planet_reviews.trench_origin import read_dbf, _xyz
from degree_split import holdt, dist_to

ARM = sys.argv[1]
g = C.graph(); a = g.area
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
BINS = ((35e3, 40e3), (40e3, 45e3))
DBANDS = ((0, 500), (500, 1000), (1000, 2000), (2000, 1e9))


def wm(x, m):
    W = a[m].sum()
    return float((a[m]*x[m]).sum()/W) if W > 0 else np.nan


def far_mask(z, valid):
    land = z > 0
    d = gl.distance_to(~land & land[nb].any(1), g.nbr, g.dist, 301e3)
    return land & valid & (d >= 300e3)


def interior(cont, src):
    return cont & (gl.distance_to(src, g.nbr, g.dist, 301e3) >= 300e3)


def binned(fields, mask, tc):
    """Per bin: share of the mask's two-bin area, and each field's mean."""
    ms = [mask & (tc >= lo) & (tc < hi) for lo, hi in BINS]
    A = sum(a[m].sum() for m in ms)
    return [a[m].sum()/A for m in ms], {k: [wm(v, m) for m in ms] for k, v in fields.items()}


def far_low(z):
    f = far_mask(z, np.ones(g.size, bool))
    return 100*a[f & (z < 200)].sum()/a[f].sum()


# Earth
E = C.earth(C.run_params(f'{ARM}/seed1001'))
ice = E['ice']; ze = E['z']
h30 = holdt(g, 'degree_1_to_30.grd')
LM = 30; L = mf.alm_l(LM)
h13 = mf.synthesis(np.where((L >= 1) & (L <= 3), mf.point_alm(g.xyz, h30*a/g.radius**2, LM), 0), LM, g.xyz)
EF = {'F': h30, 'long': h13, 'short': h30-h13}
e_far = far_mask(ze, ~ice) & E['cont']
e_int = interior(E['cont'] & ~ice, ~E['cont'] & ~ice)
s = read_dbf(DATA/'tectonicplates-master'/'PB2002_steps.dbf')
sub = np.asarray(s['STEPCLASS']) == 'SUB'
m = _xyz(np.asarray(s['STARTLONG'])[sub], np.asarray(s['STARTLAT'])[sub])+_xyz(np.asarray(s['FINALLONG'])[sub], np.asarray(s['FINALLAT'])[sub])
m /= np.linalg.norm(m, axis=1, keepdims=True)
e_dsub = np.empty(g.size)
for i in range(0, g.size, 4000):
    e_dsub[i:i+4000] = np.arccos(np.clip((g.xyz[i:i+4000]@m.T).max(1), -1, 1))*g.radius/1e3
Earth = {k: binned(EF, msk, E['Tc']) for k, msk in (('far', e_far), ('int', e_int))}
print(f"Earth: far land {a[e_far].sum()/1e12:.1f} Mkm2, interior {a[e_int].sum()/1e12:.1f} Mkm2 "
      f"(both 35-45 km: {sum(a[e_far & (E['Tc'] >= 35e3) & (E['Tc'] < 45e3)])/1e12:.1f} / "
      f"{sum(a[e_int & (E['Tc'] >= 35e3) & (E['Tc'] < 45e3)])/1e12:.1f})")
for k in ('far', 'int'):
    sh, f = Earth[k]
    print(f"  {k}: bin shares {sh[0]:.3f} / {sh[1]:.3f}; Holdt 1-30 {f['F'][0]:+.0f} / {f['F'][1]:+.0f}, "
          f"l 1-3 {f['long'][0]:+.0f} / {f['long'][1]:+.0f}, l 4-30 {f['short'][0]:+.0f} / {f['short'][1]:+.0f} m")

# Model
R = {}
for sd in C.SEEDS:
    P = C.planet(sd, 't+0000.0', ARM)
    q = np.load(f'{ARM}/seed{sd}/snapshots/t+0000.0.npz')
    lm = int(q['flow_lmax'])
    pl = mf.synthesis(q['flow_topography_alm_m'].astype(np.complex128), lm, g.xyz)
    air = P['dyn_air']; z = P['zd']-P['sea']; wet = z < 0
    fw = np.where(wet, P['p']['rho_mantle']/(P['p']['rho_mantle']-P['p']['rho_water']), 1.)
    sw = P['dyn']-air*fw
    bl = air-pl
    cont = P['cont']
    R[sd] = dict(z=z, wet=wet, fw=fw, P=pl, B=bl, S=sw, F=pl+bl+sw, T=P['T'],
                 far=far_mask(z, np.ones(g.size, bool)) & cont, int=interior(cont, ~cont),
                 dsub=dist_to(g, np.flatnonzero(q['boundary_type'] == PL.SUBDUCTION)))

print('\nQ1/Q2. Field means (m, air-loaded) in the 35-40 / 40-45 km bins; gap = sum_b w_b (model - Earth), w the '
      "model's bin shares in that mask")
G = {}
for k in ('far', 'int'):
    rows = []
    for sd in C.SEEDS:
        r = R[sd]
        sh, f = binned({x: r[x] for x in 'PBSF'}, r[k], r['T'])
        rows.append((sh, f, a[r[k]].sum()/1e12))
    sh = np.mean([x[0] for x in rows], 0); w = sh/sh.sum()
    mean = {x: np.nanmean([r[1][x] for r in rows], 0) for x in 'PBSF'}
    eS, eF = Earth[k]
    gF = float((w*(mean['F']-np.array(eF['F']))).sum())
    gL = float((w*(mean['P']-np.array(eF['long']))).sum())
    gS = float((w*(mean['B']+mean['S']-np.array(eF['short']))).sum())
    per = [float((w*(np.array(r[1]['F'])-np.array(eF['F']))).sum()) for r in rows]
    G[k] = (gF, gL, gS)
    print(f"  {k}: area {np.mean([r[2] for r in rows]):.1f} Mkm2; bin shares {sh[0]:.3f} / {sh[1]:.3f}")
    for x, nm in (('P', 'placed'), ('B', 'blind'), ('S', 'swells'), ('F', 'total')):
        print(f"     {nm:7} {mean[x][0]:+5.0f} / {mean[x][1]:+5.0f}   (per seed, weighted: "
              + ' '.join(f"{float((w*np.array(r[1][x])).sum()):+.0f}" for r in rows) + ')')
    print(f"     gap total {gF:+.0f} m (per seed {' '.join(f'{v:+.0f}' for v in per)}) = long (P - Earth l 1-3) "
          f"{gL:+.0f} + short (B + S - Earth l 4-30) {gS:+.0f}")
print(f"  G_int / G_far = {G['int'][0]:+.0f} / {G['far'][0]:+.0f} = {G['int'][0]/G['far'][0]:.2f}")

print('\nQ2 null: blind field means (m) over each seed\'s interior 35-45 km mask, own field against other seeds\' fields')
own, cross, shifts = [], [], []
S6 = list(C.SEEDS)
msk = {sd: R[sd]['int'] & (R[sd]['T'] >= 35e3) & (R[sd]['T'] < 45e3) for sd in S6}
for sd in S6:
    own.append(wm(R[sd]['B'], msk[sd]))
    cross += [wm(R[o]['B'], msk[sd]) for o in S6 if o != sd]
for k in range(1, 6):
    shifts.append(np.mean([wm(R[S6[(i+k) % 6]]['B'], msk[S6[i]]) for i in range(6)]))
print(f"  own per seed {' '.join(f'{v:+.0f}' for v in own)}; six-seed mean {np.mean(own):+.0f}")
print(f"  cross pairs (30): p2.5 {np.percentile(cross, 2.5):+.0f}, p97.5 {np.percentile(cross, 97.5):+.0f}, mean "
      f"{np.mean(cross):+.0f}; six-seed means under cyclic shifts {' '.join(f'{v:+.0f}' for v in shifts)}")
print('  same, far land 35-45 km (height-selected): own ' + ' '.join(
    f"{wm(R[sd]['B'], R[sd]['far'] & (R[sd]['T'] >= 35e3) & (R[sd]['T'] < 45e3)):+.0f}" for sd in S6))

print('\nQ3. far land below 200 m (%), frozen removal one part at a time (sea re-levelled by the mean change under water)')
out = {k: [] for k in ('saved', 'P', 'B', 'S', 'F')}
for sd in S6:
    r = R[sd]; z = r['z']
    out['saved'].append(far_low(z))
    for x in 'PBSF':
        load = r[x]*r['fw'] if x != 'S' else r[x]
        if x == 'F':
            load = (r['P']+r['B'])*r['fw']+r['S']
        out[x].append(far_low(z-load+wm(load, r['wet'])))
for k, v in out.items():
    print(f"  {k:5}: {np.mean(v):5.1f}  (per seed {' '.join(f'{x:.1f}' for x in v)})")

print('\nQ4. field means (m) on the interior (crust-defined, all crust bins) by distance from the nearest subduction')
print('   band km      | model share  P     B     S  | Earth share  l1-3  l4-30')
for b0, b1 in DBANDS:
    mm = []
    for sd in S6:
        r = R[sd]; k = r['int'] & (r['dsub'] >= b0) & (r['dsub'] < b1)
        mm.append([a[k].sum()/a[r['int']].sum(), wm(r['P'], k), wm(r['B'], k), wm(r['S'], k)])
    mm = np.nanmean(mm, 0)
    k = e_int & (e_dsub >= b0) & (e_dsub < b1)
    print(f"   {b0:5.0f}-{b1:<7.0f} | {mm[0]:.3f} {mm[1]:+5.0f} {mm[2]:+5.0f} {mm[3]:+5.0f} | "
          f"{a[k].sum()/a[e_int].sum():.3f} {wm(h13, k):+5.0f} {wm(h30-h13, k):+5.0f}")
