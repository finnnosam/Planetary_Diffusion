"""Pass 117, reported (not deciding): what crust the land's low slice (p05-15) and middle (p45-55) stand on, by
crystalline crust bin, and their share within 150 km of water; planet default and C (window, six seeds) against Earth."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback'); sys.path.insert(0, 'outputs/planet-calibration/precheck-p117-spread')
import common as C
from spread_terms import ARMS, TAGS, SEEDS, SL
from planet_landscape import graph_landscape as gl
from planet_reviews.crust_review import run_params
BINS = [(0, 25), (25, 30), (30, 35), (35, 40), (40, 45), (45, 99)]
def coastd(g, land):
    nb = g.nbr.copy(); bad = nb < 0; nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
    return gl.distance_to(~land & land[nb].any(1), g.nbr, g.dist, 151e3)
def read(z, a, land, Tkm, d):
    out = {}
    for k in ('low', 'mid'):
        q0, q1 = C.wq(z[land], a[land], SL[k]); s = land & (z >= q0) & (z <= q1); w = a[s].sum()
        out[k] = [a[s & (Tkm >= lo) & (Tkm < hi)].sum()/w for lo, hi in BINS] + [a[s & (d < 150e3)].sum()/w]
    return out
e = C.earth(run_params(ARMS['default']+'/seed1001')); land = (e['z'] > 0) & ~e['ice']
E = read(e['z'], e['a'], land, e['Tc']/1e3, coastd(e['g'], e['z'] > 0))
R = {arm: [] for arm in ARMS}
for arm, path in ARMS.items():
    for s in SEEDS:
        rr = []
        for t in TAGS:
            P = C.planet(s, t, path); z = P['zd']-P['sea']; l = (z > 0) & P['cont']
            rr.append(read(z, P['a'], l, P['T']/1e3, coastd(P['g'], z > 0)))
        R[arm].append({k: np.mean([r[k] for r in rr], 0) for k in ('low', 'mid')})
hdr = ' '.join(f'{lo}-{hi:>2}' for lo, hi in BINS) + '  <150km'
for k in ('low', 'mid'):
    print(f'{k} slice, area shares by crystalline crust (km) | within 150 km of water\n          {hdr}')
    print('  Earth   ' + ' '.join(f'{v:5.2f}' for v in E[k]))
    for arm in ARMS:
        print(f'  {arm:7} ' + ' '.join(f'{v:5.2f}' for v in np.mean([r[k] for r in R[arm]], 0)))
