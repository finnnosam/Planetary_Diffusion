"""Pass 153 (journal 211): per-node boundary length on the n = 217 graph, separated from typing: on Earth's
rasterized plates (as count.py), each plate's nodes of a type (classify_boundaries_ring) x h against the smoothed
contour length of the same plate's boundary of that type (boundary_lengths.typed_segments; each contour traced from
both plates, so a plate's own length is the sum of L over segments touching it). Also on the reference's snapshots.
  python outputs/planet-calibration/precheck-p153-trench/node_length.py [arm dir]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

exec(open('outputs/planet-calibration/precheck-p153-trench/count.py').read().split('h = np.sqrt')[0])
from planet_reviews.boundary_lengths import typed_segments
from planet_tectonics.boundaries import classify_boundaries_ring as CB


def compare(pid, omega_rows, cont, score, label):
    K = omega_rows.shape[0]
    bt, rate, tr = CB(pid.astype(np.int64), np.arange(K, dtype=np.int64), omega_rows, g.xyz, g.nbr, score, cont,
                      g.radius, p['boundary_min_mm_yr']*1e-3)
    h = np.sqrt(g.area.mean())/1e3
    poles = [dict(id=k, axis=(w/np.linalg.norm(w)).tolist() if np.linalg.norm(w) else [0, 0, 1],
                  speed_cm_yr=float(np.linalg.norm(w))*g.radius*100) for k, w in enumerate(omega_rows)]
    s = typed_segments(g, pid, poles, cont, p['boundary_min_mm_yr'])
    out = {}
    for t, nm in ((1, 'ridge'), (2, 'subduction'), (3, 'collision'), (4, 'transform')):
        nodes = float((bt == t).sum())*h                  # all plates' own nodes, x h (one side each)
        m = s['typ'] == t
        seg = float(s['L'][m].sum())*2                    # each plate's own contour: both tracings
        out[nm] = (nodes, seg)
    tot_nodes = float((bt > 0).sum())*h; tot_seg = float(s['L'][s['typ'] > 0].sum())*2
    print(f"{label}: per-plate boundary length, nodes x h against contour (thousand km): " + '; '.join(
        f"{k} {a/1e3:.1f} / {b/1e3:.1f} (x{a/max(b, 1e-9):.2f})" for k, (a, b) in out.items())
        + f"; all typed {tot_nodes/1e3:.1f} / {tot_seg/1e3:.1f} (x{tot_nodes/tot_seg:.2f}); trench nodes x h "
        f"{tr.sum()*h/1e3:.1f}")
    return tot_nodes/tot_seg


compare(pid.astype(np.int64), omega, cont, score, 'Earth (Bird)')
if len(sys.argv) > 1:
    arm = Path(sys.argv[1])
    for s_ in range(1001, 1007):
        f = arm/f'seed{s_}'/'snapshots'/'t+0000.0'
        tab = json.loads(Path(str(f)+'-plates.json').read_text())
        with np.load(str(f)+'.npz') as d:
            P = d['plate_id'].astype(np.int64); c = d['continental'].astype(bool)
            ag = np.where(np.isfinite(d['ocean_age_myr']), d['ocean_age_myr'], 0.).astype(float)
        ids = sorted(set(int(x) for x in np.unique(P)) | {r['id'] for r in tab})
        ix = {k: i for i, k in enumerate(ids)}
        om = np.zeros((len(ids), 3))
        for r in tab:
            om[ix[r['id']]] = np.array(r['axis'])*r['speed_cm_yr']*.01/g.radius
        Pl = np.array([ix[int(x)] for x in P])
        sh = np.array([(g.area*(c & (Pl == k))).sum()/max((g.area*(Pl == k)).sum(), 1.) for k in range(len(ids))])
        compare(Pl, om, c, np.where(c, 1e6+1e5*sh[Pl], -ag), f'seed{s_} 0 Myr')
