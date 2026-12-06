"""Pass 147 (journal 204): the ridge opening budget split by length and rate and by plate pair, model against Earth.
Oceanic ridges as the Codex review measured them (journal 192; reviews/2026-12-03-codex/tectonics.py): segments typed
ridge by planet_reviews.boundary_lengths.typed_segments, continent-continent rifts screened out; opening = Sum(rate x
length), km^2/yr. Each ridge segment is classed by its plate pair: 'micro' (either plate < 1 Mkm^2), else 'slab'
(either plate's trench share >= 0.1: subduction boundary on its oceanic side over its typed perimeter), else
'slab-less'. Plate speeds in a no-net-rotation frame (plate_speeds.nnr_speeds). Model: a sweep arm's saved snapshots
-40 ... 0 Myr (window mean per seed). Earth: Bird 2003 plates and poles on the same grid, CRUST1.0 continental flags.
  python outputs/planet-calibration/precheck-p147-opening/opening.py <arm dir> [seeds]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_earth.crust1 import OCEANIC, crust1_cell
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.boundary_lengths import typed_segments
from planet_reviews.force_balance_earth import POLES
from planet_reviews.plate_speeds import nnr_speeds

CLASSES = ('micro', 'slab', 'slab-less')


def measure(g, pid, omega, c):
    poles = []
    for k, w in omega.items():
        nw = np.linalg.norm(w)
        poles.append(dict(id=k, axis=w/nw if nw else [0, 0, 1], speed_cm_yr=nw*g.radius*100))
    s = typed_segments(g, pid, poles, c)
    L, typ, na, nb, ka, kb = s['L'], s['typ'], s['na'], s['nb'], s['ka'], s['kb']
    ids = np.unique(pid)
    n = int(ids.max())+1
    area = np.bincount(pid, weights=g.area, minlength=n)/1e12
    typed = typ > 0
    per = np.bincount(ka[typed], L[typed], n)+np.bincount(kb[typed], L[typed], n)
    tr = typ == 2
    trench = np.bincount(ka[tr & ~c[na]], L[tr & ~c[na]], n)+np.bincount(kb[tr & ~c[nb]], L[tr & ~c[nb]], n)
    share = np.divide(trench, per, out=np.zeros(n), where=per > 0)
    r = (typ == 1) & ~(c[na] & c[nb])
    op, Lr = -s['conv'][r], L[r]
    a1, b1 = ka[r], kb[r]
    micro = (area[a1] < 1) | (area[b1] < 1)
    slab = ~micro & ((share[a1] >= .1) | (share[b1] >= .1))
    cls = np.where(micro, 0, np.where(slab, 1, 2))
    out = {'opening': float(op@Lr)/1e6, 'length': float(Lr.sum())}
    for i, nm in enumerate(CLASSES):
        m = cls == i
        out[f'opening {nm}'] = float(op[m]@Lr[m])/1e6; out[f'length {nm}'] = float(Lr[m].sum())
    pairs = {}
    for x, y, o, l in zip(np.minimum(a1, b1), np.maximum(a1, b1), op, Lr):
        p = pairs.setdefault((int(x), int(y)), [0., 0.]); p[0] += o*l/1e6; p[1] += l
    top = sorted(pairs.values(), key=lambda v: -v[0])
    cum = np.cumsum([v[0] for v in top])/max(out['opening'], 1e-12)
    out['pairs'] = len(top); out['pairs for half'] = int(np.searchsorted(cum, .5)+1) if len(top) else 0
    out['top pair share'] = float(cum[0]) if len(top) else 0.
    _, rows = nnr_speeds(g, pid, omega, c.astype(float))
    for nm, sel in (('speed slab', lambda k, A: A >= 1 and share[k] >= .1), ('speed slab-less', lambda k, A: A >= 1 and share[k] < .1)):
        rr = [(A, v) for k, A, v, _ in rows if sel(k, A)]
        out[nm] = float(np.sqrt(np.average([v*v for _, v in rr], weights=[A for A, _ in rr]))) if rr else float('nan')
        out[nm.replace('speed', 'area')] = float(sum(A for A, _ in rr))
    out['plates >= 1 Mkm2'] = int((area >= 1).sum())
    return out


def earth(g):
    cell = crust1_cell(g)
    thick = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2][cell]
    types = np.loadtxt(DATA/'crust1'/'CNtype1-1.txt', dtype=str).ravel()[cell]
    c = ~np.isin(types, list(OCEANIC)) & (thick >= 20)
    pid = np.load(OUTPUTS/'planet-reference'/'earth-plates-n217.npz')['plate']
    om = {}
    for i, (_, lat, lon, rate) in enumerate(POLES):
        p, l = np.radians([lat, lon])
        om[i] = np.radians(rate)/1e6*np.array([np.cos(p)*np.cos(l), np.cos(p)*np.sin(l), np.sin(p)])
    return measure(g, pid, om, c)


def model(g, sd):
    rows = []
    for t in range(-40, 1, 5):
        f = sd/'snapshots'/f't{t:+07.1f}'
        tab = json.loads(Path(str(f)+'-plates.json').read_text())
        om = {r['id']: np.array(r['axis'])*r['speed_cm_yr']*.01/g.radius for r in tab}
        with np.load(str(f)+'.npz') as d:
            rows.append(measure(g, d['plate_id'], om, d['continental'].astype(bool)))
            ya = d['ocean_age_myr']; yc = ~d['continental'].astype(bool)
            rows[-1]['floor < 10 Myr per yr'] = float(g.area[yc & (ya < 10)].sum())/1e13
    return {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    seeds = [int(s) for s in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
    g = CubeSphere(217)
    E = earth(g)
    M = {s: model(g, arm/f'seed{s}') for s in seeds}
    (Path(__file__).parent/'opening-results.json').write_text(json.dumps({'arm': str(arm), 'earth': E, 'model': M}, indent=1))
    keys = [k for k in E if k != 'floor < 10 Myr per yr']
    print('measure'.ljust(26)+'Earth'.rjust(10)+''.join(f'{s:>10d}' for s in seeds))
    for k in keys+['floor < 10 Myr per yr']:
        print(k.ljust(26)+(f"{E[k]:10.2f}" if k in E else ' '*10)+''.join(f'{M[s][k]:10.2f}' for s in seeds))
    print('\nper seed: ln(opening ratio) = ln(length ratio) + ln(rate ratio); rate part; class shares of the excess opening')
    rp, cls = [], {c: [] for c in CLASSES}
    for s in seeds:
        m = M[s]
        lo = np.log(m['opening']/E['opening']); ll = np.log(m['length']/E['length'])
        rp.append((lo-ll)/lo if lo else np.nan)
        ex = m['opening']-E['opening']
        line = f"{s}: ln opening {lo:+.3f} = length {ll:+.3f} + rate {lo-ll:+.3f}; rate part {rp[-1]:.2f};"
        for c in CLASSES:
            cls[c].append((m[f'opening {c}']-E[f'opening {c}'])/ex)
            line += f" {c} {cls[c][-1]:+.2f}"
        print(line)
    print(f"six-seed median: rate part {np.median(rp):.2f}; " + ', '.join(f"{c} {np.median(cls[c]):+.2f}" for c in CLASSES))
    lx = {c: [(M[s][f'length {c}']-E[f'length {c}'])/(M[s]['length']-E['length']) for s in seeds] for c in CLASSES}
    print("class shares of the excess length, median: " + ', '.join(f"{c} {np.median(lx[c]):+.2f}" for c in CLASSES))
