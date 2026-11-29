"""Pass 128 (journal 181): Astra's test 3. Is the crystalline thickness spread the start inherits from CRUST1.0's
stable crust (EARTH_STABLE_CRUST_KM) real? Q1: CRUST1.0's reliability on the stable domain against independent Moho
sets, k = sqrt(cov(CRUST1.0, independent) / var(CRUST1.0)). Q2 (if k < 0.95): the start of seeds 1001-1006 built with
the quantiles scaled about the median by k, against the default, paired. Static. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p128-start\\start_inherit.py"""
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import OUTPUTS
from planet_landscape import graph_landscape as gl
from planet_reviews.crust_review import wpct
from planet_reviews.interior_probe import GROUPS
from planet_earth.bird import earth_boundaries
from planet_earth.crust1 import C1, crust1_cell
from planet_tectonics import start as start_mod
from planet_tectonics.params import EARTH_STABLE_CRUST_KM, EARTH_STABLE_CRUST_Q
from planet_tectonics.plates import PARAMS, PlateSim
from planet_tectonics.lithosphere import thickness_km

NB = 1000
rng = np.random.default_rng(128)
g = CubeSphere(217); a = g.area; cell = crust1_cell(g)
T = np.loadtxt(C1/'crsthk.xyz')[:, 2][cell]*1e3; S = np.loadtxt(C1/'sedthk.xyz')[:, 2][cell]*1e3
ty = np.array([l.split() for l in (C1/'CNtype1-1.txt').read_text().splitlines() if l.strip()]).ravel()[cell]
dbnd = gl.distance_to(earth_boundaries(g), g.nbr, g.dist, 5000e3)/1e3
dom = (T >= 20e3) & np.isin(ty, GROUPS['Precambrian/platform']) & (dbnd > 500)
got = [wpct((T-S)[dom], a[dom], 100*q)/1e3 for q in EARTH_STABLE_CRUST_Q]
print(f'check: the stable domain reproduces EARTH_STABLE_CRUST_KM: max |difference| '
      f'{np.max(np.abs(np.array(got)-EARTH_STABLE_CRUST_KM)):.3f} km ({dom.sum()} nodes)')
M = np.load(OUTPUTS/'planet-reference'/'moho-independent-n217.npz')
NC = 64800
Ac_all = np.bincount(cell, weights=a, minlength=NC)
Ac_dom = np.bincount(cell, weights=a*dom, minlength=NC)
dom_cell = Ac_dom >= .5*np.maximum(Ac_all, 1e-300)
Am = np.where(Ac_dom > 0, Ac_dom, 1.)
t1c = np.bincount(cell, weights=a*dom*(T-S), minlength=NC)/Am/1e3
Sc = np.bincount(cell, weights=a*dom*S, minlength=NC)/Am
latc = 89.5-np.arange(NC)//360; lonc = -179.5+np.arange(NC) % 360
blk = ((latc+90)//5).astype(int)*72+((lonc+180)//5).astype(int)


def indep(key, point):
    v = M[key].astype(float)
    cov_ = dom & np.isfinite(v)
    A = np.bincount(cell, weights=a*cov_, minlength=NC)
    H = np.bincount(cell, weights=a*cov_*np.nan_to_num(v), minlength=NC)/np.maximum(A, 1e-300)
    use = dom_cell & ((A > 0) if point else (A >= .5*Ac_dom))
    return (H*1e3-Sc)/1e3, use


def moments(x1, xi, w):
    W = w.sum(-1, keepdims=True)
    m1 = (w*x1).sum(-1, keepdims=True)/W; mi = (w*xi).sum(-1, keepdims=True)/W
    return (w*(x1-m1)*(xi-mi)).sum(-1)/W[..., 0], (w*(x1-m1)**2).sum(-1)/W[..., 0], (w*(xi-mi)**2).sum(-1)/W[..., 0]


SETS = [('USGS US-Canada composite', 'usgs_na', False), ('USGS Australia grid', 'usgs_au', False),
        ('AusMoho points, weighted', 'ausmoho_pts_w', True), ('Grad Europe', 'grad_eu', False),
        ('South America map', 'sam_grid', False), ('China map', 'china_grid', False),
        ('Szwillus (shares CRUST1.0 sources; not deciding)', 'szwillus', False)]
print('\nQ1: on the stable domain cells, k = sqrt(cov / var(CRUST1.0)); [90%] over 1,000 draws of 5 degree blocks')
pool_cov = np.zeros(NB+1); pool_v1 = np.zeros(NB+1)
for name, key, pt in SETS:
    ti, use = indep(key, pt)
    if key == 'szwillus':                    # depth below sea level: add the cells' mean elevation is not needed on
        pass                                 # stable cratons for a reliability reading (low relief); printed as is
    idx = np.flatnonzero(use & np.isfinite(ti))
    n = idx.size
    if n < 30:
        print(f'  {name}: {n} cells, not read'); continue
    w = Ac_dom[idx]; x1, xi = t1c[idx], ti[idx]
    bl = blk[idx]; ub, inv = np.unique(bl, return_inverse=True)
    picks = rng.integers(0, ub.size, (NB, ub.size))
    cnt = np.zeros((NB, ub.size)); np.add.at(cnt, (np.repeat(np.arange(NB), ub.size), picks.ravel()), 1)
    W = np.vstack([w[None], cnt[:, inv]*w[None]])
    cv, v1, vi = moments(x1, xi, W)
    k = np.sqrt(np.clip(cv/v1, 0, None))
    deciding = n >= 150 and key != 'szwillus'
    lo, hi = np.percentile(k[1:], (5, 95))
    print(f'  {name}: {n} cells{" (deciding)" if deciding else ""} | sd CRUST1.0 {np.sqrt(v1[0]):.2f} km, independent '
          f'{np.sqrt(vi[0]):.2f}, implied true {np.sqrt(max(cv[0], 0)):.2f} | r {cv[0]/np.sqrt(v1[0]*vi[0]):.2f} | '
          f'k {k[0]:.2f} [{lo:.2f} .. {hi:.2f}] | mean independent - CRUST1.0 {np.average(xi-x1, weights=w):+.1f} km')
    if deciding:
        pool_cov += cv*w.sum(); pool_v1 += v1*w.sum()          # the bootstrap draws are independent across sets
kp = np.sqrt(np.clip(pool_cov/pool_v1, 0, None))
klo, khi = np.percentile(kp[1:], (5, 95))
print(f'\npooled k over the deciding sets: {kp[0]:.3f} [{klo:.3f} .. {khi:.3f}]')
if kp[0] <= .90 and khi < .95:
    call = 'inflated'
elif kp[0] >= .95 or khi >= 1.:
    call = 'supported'
else:
    call = 'part'
print(f'rule: Q1 reads "{call}"')

# reported: the thickness-L relation at the start and at 0 Myr of today's reference
P = dict(PARAMS)


def l_slope(th, L, m):
    x, y, w = th[m]/1e3, L[m], a[m]
    xm = np.average(x, weights=w); ym = np.average(y, weights=w)
    return float((w*(x-xm)*(y-ym)).sum()/(w*(x-xm)**2).sum())


REF = Path('outputs/planet-calibration/sweep-20261129-132032/isolated_hidden-keep')
print('\nreported: slope of L (km) on crystalline thickness (km) on continental crust 30-45 km: start | 0 Myr (reference)')
for s in range(1001, 1007):
    sim = PlateSim(g, seed=s, t0=-250., params={'threads': 2.0})
    w = sim.world; Lw = thickness_km(sim.t-w['therm'], sim.p)
    m = w['cont'] & (w['thick'] >= 30e3) & (w['thick'] < 45e3)
    d = np.load(REF/f'seed{s}'/'snapshots'/'t+0000.0.npz')
    L0 = thickness_km(d['lithosphere_age_myr'].astype(float), sim.p)
    th0 = d['crust_thickness_m'].astype(float); c0 = d['continental'].astype(bool)
    m0 = c0 & (th0 >= 30e3) & (th0 < 45e3) & np.isfinite(L0)
    print(f'  {s}: {l_slope(w["thick"], Lw, m & np.isfinite(Lw)):+.2f} | {l_slope(th0, L0, m0):+.2f} km/km')

if call == 'supported':
    print('\nQ2 not run (Q1 reads "supported")')
    raise SystemExit
k = float(kp[0])
q = np.array(EARTH_STABLE_CRUST_KM); med = float(np.interp(.5, EARTH_STABLE_CRUST_Q, q))
scaled = tuple(med+k*(q-med))
print(f'\nQ2: quantiles scaled about the median {med:.2f} km by k = {k:.3f}: p10 / 50 / 90 '
      f'{np.interp(.1, EARTH_STABLE_CRUST_Q, scaled):.2f} / {med:.2f} / {np.interp(.9, EARTH_STABLE_CRUST_Q, scaled):.2f} km')


def iqr(v, w):
    o = np.argsort(v); cc = np.cumsum(w[o])/w.sum()
    q25, q75 = v[o][np.searchsorted(cc, .25)], v[o][np.searchsorted(cc, .75)]
    return float(q75-q25)


falls = 0
print('seed | interior land elevation IQR, m: default / scaled (change) | interior crystalline IQR, km: default / scaled')
for s in range(1001, 1007):
    out = []
    for target in (EARTH_STABLE_CRUST_KM, scaled):
        start_mod.EARTH_STABLE_CRUST_KM = target
        sim = PlateSim(g, seed=s, t0=-250., params={'threads': 2.0})
        z = sim.state()['elevation_m'].astype(float); w = sim.world
        inner = w['cont'] & (gl.distance_to(~w['cont'], g.nbr, g.dist, 5000e3) > 300e3)
        land = inner & (z > 0)
        out.append((iqr(z[land], a[land]), iqr(w['thick'][inner]/1e3, a[inner])))
    start_mod.EARTH_STABLE_CRUST_KM = EARTH_STABLE_CRUST_KM
    ch = out[1][0]/out[0][0]-1
    falls += ch <= -.15
    print(f'  {s} | {out[0][0]:.0f} / {out[1][0]:.0f} ({ch:+.1%}) | {out[0][1]:.2f} / {out[1][1]:.2f}')
print(f'rule: Q2 interior land IQR falls by >= 15% on {falls} of 6 seeds'
      + (' -> name the arm' if falls == 6 else ' -> the inheritance is small for the height spread'))
