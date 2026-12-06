"""Pass 153 (journal 211): the speed law's trench and ridge counts (motion._driving: nodes x h / 2) on Earth's own
plates, against Bird's (2003) step lengths.

Bird's plates rasterized on CubeSphere(217) (force_balance_earth.earth_plates), his poles in the no-net-rotation frame,
the continental flag of earth_plates (elevation > -1,000 m), the overlap score as the model's (_score: continent beats
ocean, younger ocean beats older; Earth's seafloor age). Boundaries typed by the model's default classifier
(classify_boundaries_ring, boundary_min_mm_yr). Count per plate: trench nodes x h/2 (L_slab), ridge nodes x h/2
(L_ridge). Bird: SUB steps on the downgoing plate, OSR and CRB on both plates (length_law_omega's reading).
  python outputs/planet-calibration/precheck-p153-trench/count.py"""
import glob
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_reviews import force_balance_earth as FB
from planet_tectonics.boundaries import classify_boundaries_ring
from planet_tectonics.params import PARAMS as p

g, pid, names, contf = FB.earth_plates()
cont = contf > .5
K = len(names)
w = FB.earth_omega(g, pid, names)                       # rad/s, NNR
omega = np.stack([w[k] for k in range(K)])*FB.YR        # rad/yr
age = np.load(OUTPUTS/'planet-reference'/'earth-seafloor-age-n217.npz')['age_myr'].astype(float)
age = np.where(np.isfinite(age), age, 0.)
share = np.array([(g.area*(cont & (pid == k))).sum()/max((g.area*(pid == k)).sum(), 1.) for k in range(K)])
score = np.where(cont, 1e6+1e5*share[pid], -age)
bt, rate, trench = classify_boundaries_ring(pid.astype(np.int64), np.arange(K, dtype=np.int64), omega, g.xyz, g.nbr,
                                           score, cont, g.radius, p['boundary_min_mm_yr']*1e-3)
h = np.sqrt(g.area.mean())/1e3                           # km
Ls_c = np.bincount(pid[trench], minlength=K)*h/2
Lr_c = np.bincount(pid[bt == 1], minlength=K)*h/2
st = FB.earth_steps(names, FB._rings())
Ls_b = np.zeros(K); Lr_b = np.zeros(K)
for i in range(len(st['L'])):
    a, b, L, c = st['A'][i], st['B'][i], st['L'][i]/1e3, st['cls'][i]
    if c == 'SUB':
        Ls_b[st['down'][i]] += L
    elif c in ('OSR', 'CRB'):
        Lr_b[a] += L; Lr_b[b] += L
# the count on the both-sides reading: subduction nodes of either side (a line seen from both sides, halved)
Lsub_both = np.bincount(pid[bt == 2], minlength=K)*h/2
area = np.bincount(pid, g.area, K)/1e12
cf = np.bincount(pid, g.area*cont, K)/1e12/np.maximum(area, 1e-12)


def target(Ls, Lr):
    t = p['v_min_cm_yr']+(p['v_slab_cm_yr']-p['v_min_cm_yr'])*np.minimum(1., Ls/p['slab_ref_km']) \
        + p['v_ridge_cm_yr']*np.minimum(1., Lr/p['ridge_ref_km'])
    return t*(1-p['cont_drag']*cf)                     # collision term left out of both (Bird's CCB not counted here)


tc, tb = target(Ls_c, Lr_c), target(Ls_b, Lr_b)
rms = lambda t: float(np.sqrt(np.average(t*t, weights=area)))
print(f"h = {h:.1f} km. Totals, thousand km: trench count {Ls_c.sum()/1e3:.1f} against Bird SUB {Ls_b.sum()/1e3:.1f} "
      f"(x{Ls_c.sum()/Ls_b.sum():.2f}); subduction nodes of both sides {Lsub_both.sum()/1e3:.1f}; ridge count (per plate, "
      f"both sides) {Lr_c.sum()/1e3:.1f} against Bird OSR+CRB on both plates {Lr_b.sum()/1e3:.1f} (x{Lr_c.sum()/Lr_b.sum():.2f})")
big = Ls_b >= 1000
r = Ls_c[big]/Ls_b[big]
print(f"plates with >= 1,000 km of Bird trench: {big.sum()}; count / Bird median {np.median(r):.2f} (range {r.min():.2f}-{r.max():.2f})")
for k in np.argsort(-Ls_b):
    if Ls_b[k] < 500 and Ls_c[k] < 500:
        continue
    print(f"  {names[k]}: area {area[k]:6.1f} Mkm2  trench count {Ls_c[k]:7.0f}  Bird {Ls_b[k]:7.0f}  ridge count {Lr_c[k]:7.0f}"
          f"  Bird {Lr_b[k]:7.0f}  target {tc[k]:.2f} / {tb[k]:.2f} cm/yr")
print(f"law's target speed, area RMS: from counts {rms(tc):.2f}, from Bird's lengths {rms(tb):.2f} cm/yr")
# polarity: on plates Bird has subducting (>= 1,000 km), share of their subduction-typed nodes the classifier puts down
sub = bt == 2
for k in np.flatnonzero(big):
    pass
dn = np.isin(pid, np.flatnonzero(Ls_b > 0))
print(f"polarity: of subduction-typed nodes on plates with any Bird SUB, {trench[sub & dn].mean():.2f} are trench "
      f"(downgoing); on plates with no Bird SUB, {trench[sub & ~dn].mean():.2f}")
