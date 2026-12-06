"""Pass 151 (journal 209): the ridge flux per unit of plate motion split exactly into ridge length, opening share
and how fast the plates beside the ridges move against the average plate.

Ridge-typed segments (boundary_lengths.typed_segments). At each midpoint both plates' surface velocities in the
no-net-rotation frame (plate_speeds.nnr_speeds' net rotation): s = |v_a| + |v_b|; opening o. Length-weighted:
L, s_bar = sum(L s)/L, e = sum(L o)/sum(L s); F = L e s_bar; V = area-weighted RMS NNR speed; G = F/V.
Earth: Bird 2003 on the n = 217 graph (pass 147). Model: an arm's snapshots -40 ... 0 Myr.
  python outputs/planet-calibration/precheck-p151-parts/parts.py <arm dir> [seeds]"""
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
SLOW = 2.5          # cm/yr: Earth's RMS speed of plates without slabs (pass 150)
CLASSES = ('micro', 'slab', 'slab-less')


def measure(pid, omega, c):
    poles = []
    for k, w in omega.items():
        nw = np.linalg.norm(w)
        poles.append(dict(id=k, axis=(w/nw if nw else np.array([0., 0., 1.])).tolist(), speed_cm_yr=nw*g.radius*100))
    sg = typed_segments(g, pid, poles, c)
    L, typ, ka, kb, na, nb, mid = sg['L'], sg['typ'], sg['ka'], sg['kb'], sg['na'], sg['nb'], sg['mid']
    w0, rows = nnr_speeds(g, pid, omega, c.astype(float))
    A = {k: a for k, a, _, _ in rows}
    v = np.array([x for _, _, x, _ in rows]); Aw = np.array([a for _, a, _, _ in rows])
    V = float(np.sqrt(np.average(v*v, weights=Aw)))
    n = int(max(pid.max(), max(omega)))+1
    typed = typ > 0
    per = np.bincount(ka[typed], L[typed], n)+np.bincount(kb[typed], L[typed], n)
    tr = typ == 2
    trench = np.bincount(ka[tr & ~c[na]], L[tr & ~c[na]], n)+np.bincount(kb[tr & ~c[nb]], L[tr & ~c[nb]], n)
    share = np.divide(trench, per, out=np.zeros(n), where=per > 0)
    r = typ == 1
    Lr, o, m = L[r], -sg['conv'][r], mid[r]
    sp = lambda k: np.linalg.norm(np.cross(np.stack([omega.get(int(x), np.zeros(3)) for x in k])-w0, m), axis=1)*g.radius*100
    va, vb = sp(ka[r]), sp(kb[r])                          # cm/yr
    s = (va+vb)*10.                                        # mm/yr, as o
    out = {'F': float(o@Lr)/1e6, 'V': V, 'L': float(Lr.sum()), 's_bar': float(s@Lr/Lr.sum()), 'e': float(o@Lr/(s@Lr))}
    out['G'] = out['F']/V
    out['s_bar/V'] = out['s_bar']/10/V
    out['slow side share'] = float(Lr[np.minimum(va, vb) < SLOW].sum()/Lr.sum())
    a1, b1 = ka[r], kb[r]
    area = lambda k: np.array([A.get(int(x), 0.) for x in k])
    micro = (area(a1) < 1) | (area(b1) < 1)
    slab = ~micro & ((share[a1] >= .1) | (share[b1] >= .1))
    cls = np.where(micro, 0, np.where(slab, 1, 2))
    for i, nm in enumerate(CLASSES):
        q = cls == i
        out[f'length {nm}'] = float(Lr[q].sum())
        out[f's_bar/V {nm}'] = float(s[q]@Lr[q]/max(Lr[q].sum(), 1e-9))/10/V
        out[f'e {nm}'] = float(o[q]@Lr[q]/max(s[q]@Lr[q], 1e-9))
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


def seed(sd):
    rows = []
    for t in range(-40, 1, 5):
        f = Path(sd)/'snapshots'/f't{t:+07.1f}'
        tab = json.loads(Path(str(f)+'-plates.json').read_text())
        om = {r['id']: np.array(r['axis'])*r['speed_cm_yr']*.01/g.radius for r in tab}
        with np.load(str(f)+'.npz') as d:
            rows.append(measure(d['plate_id'], om, d['continental'].astype(bool)))
    return {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    seeds = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
    E = earth()
    with ProcessPoolExecutor(6) as ex:
        W = dict(zip(seeds, ex.map(seed, [arm/f'seed{x}' for x in seeds])))
    (HERE/f'parts-{arm.parent.name}.json').write_text(json.dumps({'arm': str(arm), 'earth': E, 'window': W}, indent=1))
    print(f"window -40 ... 0 Myr, {arm}")
    print('measure'.ljust(20)+'Earth'.rjust(10)+''.join(f'{x:>10d}' for x in seeds))
    for k in E:
        print(k.ljust(20)+f"{E[k]:10.3f}"+''.join(f'{W[x][k]:10.3f}' for x in seeds))
    parts = {'length': [], 'opening share': [], 'ridges among fast plates': []}
    dom = {k: 0 for k in parts}
    for x in seeds:
        lg = np.log(W[x]['G']/E['G'])
        p = {'length': np.log(W[x]['L']/E['L']), 'opening share': np.log(W[x]['e']/E['e']),
             'ridges among fast plates': np.log(W[x]['s_bar/V']/E['s_bar/V'])}
        for k in parts:
            parts[k].append(p[k]/lg)
            dom[k] += p[k]/lg >= .5
        print(f"{x}: ln G/G_E {lg:+.3f} = " + ' + '.join(f"{k} {p[k]:+.3f}" for k in parts))
    print('six-seed medians of the parts (share of ln G/G_E): ' + '; '.join(
        f"{k} {np.median(v):.2f} (>= 0.5 on {dom[k]} seeds)" for k, v in parts.items()))
