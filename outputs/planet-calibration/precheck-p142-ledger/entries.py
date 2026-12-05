"""Pass 142 (journal 199) Q1: every crust-ledger entry and crust_budget booked term, whole-run rate per seed, arm B minus
arm A (paired), from the runs' saved series. Usage: entries.py <control arm> <arm> [t0 t1]"""
import json, sys
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_reviews import crust_budget as cb
g = CubeSphere(217)
A, B = Path(sys.argv[1]), Path(sys.argv[2])
T = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else None


def rates(seed):
    st = json.loads((seed/'stats.json').read_text()); p = cb.run_params(seed)
    t0, t1 = T or (st['series'][0]['time_myr'], 0.)
    S = {round(r['time_myr'], 3): r for r in st['series']}
    a, b = S[round(t0, 3)], S[round(t1, 3)]; yr = (t1-t0)*1e6
    la, lb = a.get('crust_ledger_km3', {}), b['crust_ledger_km3']
    out = {'L.'+k: (lb.get(k, 0.)-la.get(k, 0.))/yr for k in set(la) | set(lb)}
    bud = cb.budget(seed, g, t0, t1, p, st)['crust']
    out.update({'B.'+k: v for k, v in bud.items() if isinstance(v, (int, float))})
    out['dV'] = (b['continental_volume_km3']-a['continental_volume_km3'])/yr
    return out


ra = {s.name: rates(s) for s in sorted(A.glob('seed*'))}
rb = {s: rates(B/s) for s in ra if (B/s).exists()}
keys = sorted(set().union(*[set(r) for r in ra.values()], *[set(r) for r in rb.values()]))
print(f"{'entry':34s} {'A mean':>8s} {'B mean':>8s} {'B-A':>8s}  per seed B-A (km3/yr)")
for k in keys:
    av = np.array([ra[s].get(k, 0.) for s in rb]); bv = np.array([rb[s].get(k, 0.) for s in rb]); d = bv-av
    if np.abs(d).max() < 5e-3 and np.abs(av).max() < 5e-3:
        continue
    print(f"{k:34s} {av.mean():+8.3f} {bv.mean():+8.3f} {d.mean():+8.3f}  " + ' '.join(f'{x:+.3f}' for x in d)
          + f"   same sign {max((d > 0).sum(), (d < 0).sum())}/{d.size}")
