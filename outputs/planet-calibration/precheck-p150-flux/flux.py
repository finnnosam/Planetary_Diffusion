"""Pass 150 (journal 208): the ocean's renewal rate split into plate speed and the network's flux per unit motion.

F = sum of length x opening over ridge-typed segments (boundary_lengths.typed_segments; continental rifts included),
km^2/yr; V = area-weighted RMS surface speed in a no-net-rotation frame (plate_speeds.nnr_speeds), cm/yr; G = F / V.
Also the closing flux (subduction + collision; equals F for rigid plates up to typing thresholds), and V by plate
kind: slab-attached (trench share of the typed perimeter on the plate's oceanic side >= 0.1, pass 147) or not.
Earth: Bird 2003 plates and poles on the n = 217 graph, CRUST1.0 continental flags (as pass 147).
Model: a sweep arm's snapshots; window -40 ... 0 Myr (every saved snapshot) and every 10 Myr over the run.
  python outputs/planet-calibration/precheck-p150-flux/flux.py <arm dir> [seeds]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from planet_earth.crust1 import OCEANIC, crust1_cell
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.boundary_lengths import typed_segments
from planet_reviews.force_balance_earth import POLES
from planet_reviews.plate_speeds import nnr_speeds

HERE = Path(__file__).parent
g = CubeSphere(217)


def measure(pid, omega, c):
    poles = []
    for k, w in omega.items():
        nw = np.linalg.norm(w)
        poles.append(dict(id=k, axis=(w/nw if nw else np.array([0., 0., 1.])).tolist(), speed_cm_yr=nw*g.radius*100))
    s = typed_segments(g, pid, poles, c)
    L, typ, ka, kb, na, nb = s['L'], s['typ'], s['ka'], s['kb'], s['na'], s['nb']
    op = -s['conv']
    r = typ == 1
    cl = (typ == 2) | (typ == 3)
    n = int(max(pid.max(), max(omega))) + 1
    typed = typ > 0
    per = np.bincount(ka[typed], L[typed], n)+np.bincount(kb[typed], L[typed], n)
    tr = typ == 2
    trench = np.bincount(ka[tr & ~c[na]], L[tr & ~c[na]], n)+np.bincount(kb[tr & ~c[nb]], L[tr & ~c[nb]], n)
    share = np.divide(trench, per, out=np.zeros(n), where=per > 0)
    _, rows = nnr_speeds(g, pid, omega, c.astype(float))
    A = np.array([a for _, a, _, _ in rows]); v = np.array([x for _, _, x, _ in rows])
    slab = np.array([share[k] >= .1 for k, _, _, _ in rows])
    V = float(np.sqrt(np.average(v*v, weights=A)))
    out = {'F': float(op[r]@L[r])/1e6, 'closing': float(-op[cl]@L[cl])/1e6, 'ridge_km': float(L[r].sum()),
           'trench_km': float(L[tr].sum()), 'V': V, 'plates': int((A >= 1).sum())}
    out['G'] = out['F']/V
    for nm, m in (('slab', slab), ('other', ~slab)):
        out[f'area {nm}'] = float(A[m].sum())
        out[f'V {nm}'] = float(np.sqrt(np.average(v[m]**2, weights=A[m]))) if m.any() else float('nan')
    return out


def earth():
    cell = crust1_cell(g)
    thick = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2][cell]
    types = np.loadtxt(DATA/'crust1'/'CNtype1-1.txt', dtype=str).ravel()[cell]
    c = ~np.isin(types, list(OCEANIC)) & (thick >= 20)
    pid = np.load(OUTPUTS/'planet-reference'/'earth-plates-n217.npz')['plate']
    om = {}
    for i, (_, lat, lon, rate) in enumerate(POLES):
        p, l = np.radians([lat, lon])
        om[i] = np.radians(rate)/1e6*np.array([np.cos(p)*np.cos(l), np.cos(p)*np.sin(l), np.sin(p)])
    return measure(pid, om, c)


def snap(sd, t):
    f = sd/'snapshots'/f't{t:+07.1f}'
    tab = json.loads(Path(str(f)+'-plates.json').read_text())
    om = {r['id']: np.array(r['axis'])*r['speed_cm_yr']*.01/g.radius for r in tab}
    with np.load(str(f)+'.npz') as d:
        out = measure(d['plate_id'], om, d['continental'].astype(bool))
        ya = d['ocean_age_myr']; yc = ~d['continental'].astype(bool)
        out['young_per_yr'] = float(g.area[yc & (ya < 10)].sum())/1e13
    return out


def seed(sd):
    sd = Path(sd)
    win = [snap(sd, t) for t in range(-40, 1, 5)]
    series = {t: snap(sd, t) for t in range(-250, 1, 10)}
    return {k: float(np.mean([r[k] for r in win])) for k in win[0]}, series


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    seeds = [int(s) for s in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
    E = earth()
    with ProcessPoolExecutor(6) as ex:
        res = dict(zip(seeds, ex.map(seed, [arm/f'seed{s}' for s in seeds])))
    W = {s: res[s][0] for s in seeds}
    (HERE/f'flux-{arm.parent.name}.json').write_text(json.dumps(
        {'arm': str(arm), 'earth': E, 'window': W, 'series': {s: res[s][1] for s in seeds}}, indent=1))
    keys = ['F', 'closing', 'young_per_yr', 'V', 'G', 'ridge_km', 'trench_km', 'plates', 'area slab', 'V slab',
            'area other', 'V other']
    print(f"window -40 ... 0 Myr, {arm}")
    print('measure'.ljust(14)+'Earth'.rjust(10)+''.join(f'{s:>10d}' for s in seeds))
    for k in keys:
        print(k.ljust(14)+(f"{E[k]:10.2f}" if k in E else ' '*10)+''.join(f'{W[s][k]:10.2f}' for s in seeds))
    sp = []
    for s in seeds:
        lf, lv, lg = (np.log(W[s][k]/E[k]) for k in ('F', 'V', 'G'))
        sp.append(lv/lf)
        print(f"{s}: ln F/F_E {lf:+.3f} = speed {lv:+.3f} + geometry {lg:+.3f}; speed part {lv/lf:.2f}; "
              f"opening / young inventory {W[s]['F']/W[s]['young_per_yr']:.2f}")
    print(f"six-seed median speed part {np.median(sp):.2f}")
    ln = lambda s, k: np.log(W[s][k]/E[k])
    print("V by kind (median over seeds): slab area x{:.2f}, slab speed x{:.2f}; other area x{:.2f}, other speed x{:.2f}".format(
        *(np.median([W[s][k]/E[k] for s in seeds]) for k in ('area slab', 'V slab', 'area other', 'V other'))))
    print('\nseries, six-seed means (t: F km2/yr, V cm/yr, G, ridge k km, plates >= 1 Mkm2, young/10 Myr)')
    for t in range(-250, 1, 10):
        m = lambda k: np.mean([res[s][1][t][k] for s in seeds])
        print(f"{t:+5d}: F {m('F'):5.2f}  V {m('V'):5.2f}  G {m('G'):5.3f}  ridge {m('ridge_km')/1e3:6.1f}  "
              f"plates {m('plates'):5.1f}  young {m('young_per_yr'):5.2f}  slab area {m('area slab'):5.0f}")
