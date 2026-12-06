"""Pass 152 (journal 210): the ridge flux split by ridge class (micro / slab / slab-less, pass 147), each class's flux
F_c = L_c e_c s_c (length, opening share, absolute NNR speed of the two plates beside the ridge), model window
-40 ... 0 Myr against Earth (Bird 2003). Reuses pass 151's segment setup (precheck-p151-parts/parts.py).
  python outputs/planet-calibration/precheck-p152-classes/classes.py <arm dir> [seeds]"""
import glob
import importlib.util
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location('parts151', HERE.parent/'precheck-p151-parts'/'parts.py')
P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
C = P.CLASSES


def per_class(m):
    """F_c (km^2/yr), L_c (km), e_c, s_c (mm/yr) from pass 151's per-class fields of one snapshot."""
    out = {}
    for c in C:
        L, e, s = m[f'length {c}'], m[f'e {c}'], m[f's_bar/V {c}']*m['V']*10.
        out[c] = {'L': L, 'e': e, 's': s, 'F': L*e*s/1e6}
    return out


def seed(sd):
    rows = []
    for t in range(-40, 1, 5):
        f = Path(sd)/'snapshots'/f't{t:+07.1f}'
        tab = json.loads(Path(str(f)+'-plates.json').read_text())
        om = {r['id']: np.array(r['axis'])*r['speed_cm_yr']*.01/P.g.radius for r in tab}
        with np.load(str(f)+'.npz') as d:
            rows.append(per_class(P.measure(d['plate_id'], om, d['continental'].astype(bool))))
    # flux and length are additive: window means; e and s as flux- and length-weighted means over the snapshots
    out = {}
    for c in C:
        F = np.mean([r[c]['F'] for r in rows]); L = np.mean([r[c]['L'] for r in rows])
        Ls = np.mean([r[c]['L']*r[c]['s'] for r in rows])
        out[c] = {'F': float(F), 'L': float(L), 's': float(Ls/L) if L else 0., 'e': float(F*1e6/Ls) if Ls else 0.}
    return out


if __name__ == '__main__':
    arm = Path(sys.argv[1])
    seeds = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
    E = per_class(P.earth())
    with ProcessPoolExecutor(6) as ex:
        W = dict(zip(seeds, ex.map(seed, [arm/f'seed{x}' for x in seeds])))
    (HERE/f'classes-{arm.parent.name}.json').write_text(json.dumps({'arm': str(arm), 'earth': E, 'window': W}, indent=1))
    print(f"window -40 ... 0 Myr, {arm}")
    for c in C:
        print(f"{c:9s} Earth: F {E[c]['F']:.2f} km2/yr, L {E[c]['L']/1e3:.1f}k km, e {E[c]['e']:.3f}, s {E[c]['s']:.1f} mm/yr")
        for x in seeds:
            w = W[x][c]
            print(f"          {x}: F {w['F']:.2f}, L {w['L']/1e3:.1f}k, e {w['e']:.3f}, s {w['s']:.1f}")
    share, parts = [], {'length': [], 'opening share': [], 'speed': []}
    FE = sum(E[c]['F'] for c in C)
    for x in seeds:
        dF = {c: W[x][c]['F']-E[c]['F'] for c in C}
        tot = sum(dF.values())
        share.append(dF['slab']/tot)
        s = W[x]['slab']; e = E['slab']
        lf = np.log(s['F']/e['F'])
        p = {'length': np.log(s['L']/e['L']), 'opening share': np.log(s['e']/e['e']), 'speed': np.log(s['s']/e['s'])}
        for k in parts:
            parts[k].append(p[k]/lf)
        print(f"{x}: total F {sum(W[x][c]['F'] for c in C):.2f} (Earth {FE:.2f}); excess by class "
              + ', '.join(f"{c} {dF[c]:+.2f}" for c in C) + f"; slab share {dF['slab']/tot:.2f}; slab ln F ratio {lf:+.3f} = "
              + ' + '.join(f"{k} {p[k]:+.3f}" for k in parts))
    print(f"six-seed medians: slab-class share of the excess {np.median(share):.2f}; parts of the slab class's ln ratio: "
          + '; '.join(f"{k} {np.median(v):.2f} (>= 0.5 on {sum(np.array(v) >= .5)} seeds)" for k, v in parts.items()))
