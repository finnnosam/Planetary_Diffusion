"""Pass 154 (journal 212): the speed law's inputs and target speeds on a sweep arm's saved states, read as 'nodes'
(own nodes x h / 2) and as 'contour' (planet_grid.contour.plate_lengths), for the sweep's prediction.

Static: each snapshot's plates and poles (the plate table), boundaries typed by the default classifier
(classify_boundaries_ring, polarity per node; the run's per-pair polarity is not saved), the score as the model's
(_score). Per plate: L_slab, L_ridge, L_coll both ways and the law's target speed from each; reported as totals and
the area-weighted RMS target, window -40 ... 0 Myr. Development seeds only (design use).
  python outputs/planet-calibration/precheck-p154-contour/replay.py <arm dir> [seeds]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from planet_grid.contour import plate_lengths
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.boundaries import classify_boundaries_ring
from planet_tectonics.params import COLLISION, PARAMS as p, RIDGE

g = CubeSphere(217)
h = np.sqrt(g.area.mean())


def target(Ls, Lr, Lc, cf):
    t = p['v_min_cm_yr']+(p['v_slab_cm_yr']-p['v_min_cm_yr'])*np.minimum(1., Ls/p['slab_ref_km']) \
        + p['v_ridge_cm_yr']*np.minimum(1., Lr/p['ridge_ref_km'])
    return t*(1-p['cont_drag']*cf)/(1+Lc/p['collision_ref_km'])


def snap(f):
    tab = json.loads(Path(str(f)+'-plates.json').read_text())
    with np.load(str(f)+'.npz') as z:
        own = z['plate_id'].astype(np.int64); cont = z['continental'].astype(bool)
        age = np.nan_to_num(z['ocean_age_myr'].astype(float))
    ids, slot = np.unique(own, return_inverse=True)
    K = len(ids)
    byid = {r['id']: r for r in tab}
    omega = np.stack([np.asarray(byid[int(k)]['axis'])*byid[int(k)]['speed_cm_yr']*1e-2/g.radius for k in ids])
    area = np.bincount(slot, g.area, K)
    share = np.bincount(slot, g.area*cont, K)/g.area.sum()
    score = np.where(cont, 1e6+1e5*share[slot], -age)
    bt, rate, trench = classify_boundaries_ring(slot, np.arange(K, dtype=np.int64), omega, g.xyz, g.nbr, score, cont,
                                               g.radius, p['boundary_min_mm_yr']*1e-3)
    flags = [trench, bt == RIDGE, bt == COLLISION]
    N = np.stack([np.bincount(slot[f], minlength=K)*h/2e3 for f in flags])
    C = plate_lengths(g, slot, flags)/1e3
    cf = np.bincount(slot, g.area*cont, K)/area
    tn, tc = target(*N, cf), target(*C, cf)
    rms = lambda t: float(np.sqrt(np.average(t*t, weights=area)))
    big = area >= 1e12
    return {'N': N.sum(1).tolist(), 'C': C.sum(1).tolist(), 'rms_nodes': rms(tn), 'rms_contour': rms(tc),
            'slab_saturated_nodes': float(area[N[0] >= p['slab_ref_km']].sum()/area.sum()),
            'slab_saturated_contour': float(area[C[0] >= p['slab_ref_km']].sum()/area.sum()),
            'ratio_big_median': float(np.median(tc[big]/tn[big])) if big.any() else np.nan}


def seed(sd):
    rows = [snap(Path(sd)/'snapshots'/f't{t:+07.1f}') for t in range(-40, 1, 5)]
    return {k: (np.mean([r[k] for r in rows], 0).tolist()) for k in rows[0]}


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    seeds = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
    with ProcessPoolExecutor(6) as ex:
        W = dict(zip(seeds, ex.map(seed, [arm/f'seed{x}' for x in seeds])))
    print(f"window -40 ... 0 Myr, {arm}; lengths in thousand km (trench, ridge, collision), nodes -> contour")
    for x in seeds:
        w = W[x]
        print(f"{x}: " + ', '.join(f"{n} {a/1e3:.1f} -> {b/1e3:.1f} (x{b/a:.2f})" for n, a, b in
                                    zip(('trench', 'ridge', 'collision'), w['N'], w['C']))
              + f"; target RMS {w['rms_nodes']:.2f} -> {w['rms_contour']:.2f} cm/yr (x{w['rms_contour']/w['rms_nodes']:.3f})"
              + f"; area on plates with saturated slab {w['slab_saturated_nodes']:.2f} -> {w['slab_saturated_contour']:.2f}"
              + f"; plates >= 1 Mkm2 target ratio median {w['ratio_big_median']:.3f}")
    r = [W[x]['rms_contour']/W[x]['rms_nodes'] for x in seeds]
    print(f"six-seed median target RMS ratio {np.median(r):.3f} ({min(r):.3f}-{max(r):.3f})")
    (Path(__file__).parent/f'replay-{arm.parent.name}.json').write_text(json.dumps(W, indent=1))
