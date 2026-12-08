"""Pass 161 (journal 221): the high tail per arm, window mean over the saved snapshots -40 ... 0 Myr (and 0 Myr).
Land above 4 km and above 3 km (% of land, heights above the run's sea), land p99 above the sea (m), the largest
connected area above 4 km (Mkm2, graph neighbours), and continental area with crystalline crust >= 65 / >= 70 km
(Mkm2, land or not). Earth: ETOPO on the same nodes, ice regions out, CRUST1.0 crystalline on its continental domain.
python hightail.py <arm dir> [<arm dir> ...]   (seeds: PLANET_SEEDS or 1001-1006)"""
import sys, glob, os
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
from pathlib import Path
import numpy as np
import common as C

g = C.graph(); a = g.area; nbr = g.nbr


def largest(m):
    seen = np.zeros(m.size, bool); best = 0.
    for s in np.flatnonzero(m):
        if seen[s]:
            continue
        stack = [s]; seen[s] = True; tot = 0.
        while stack:
            i = stack.pop(); tot += a[i]
            for j in nbr[i]:
                if j >= 0 and m[j] and not seen[j]:
                    seen[j] = True; stack.append(j)
        best = max(best, tot)
    return best/1e12


def measures(z, land, tc, cont):
    A = a[land].sum()
    return dict(a4=100*a[land & (z >= 4000)].sum()/A, a3=100*a[land & (z >= 3000)].sum()/A,
                p99=float(C.wq(z[land], a[land], .99)), p50=float(C.wq(z[land], a[land], .5)),
                big4=largest(land & (z >= 4000)),
                c65=a[cont & (tc >= 65e3)].sum()/1e12, c70=a[cont & (tc >= 70e3)].sum()/1e12)


KEYS = ['a4', 'a3', 'p99', 'p50', 'big4', 'c65', 'c70']
FMT = dict(a4='{:.2f}', a3='{:.2f}', p99='{:.0f}', p50='{:.0f}', big4='{:.3f}', c65='{:.3f}', c70='{:.3f}')
E = C.earth(C.run_params(f'{sys.argv[1]}/seed{C.SEEDS[0]}'))
ok = ~E['ice']
me = measures(E['z'], (E['z'] > 0) & ok, E['Tc'], E['cont'] & ok)
print('Earth: ' + '  '.join(f"{k} {FMT[k].format(me[k])}" for k in KEYS))
for arm in sys.argv[1:]:
    rows0, rowsw = [], []
    for s in C.SEEDS:
        tags = sorted(Path(f'{arm}/seed{s}/snapshots').glob('t*.npz'))
        tags = [t.stem for t in tags if not t.stem.endswith('plates') and -40.001 <= float(t.stem[1:]) <= 0.001]
        win = []
        for t in tags:
            P = C.planet(s, t, arm); z = P['zd']-P['sea']
            r = measures(z, z > 0, P['T'], P['cont']); win.append(r)
            if t == 't+0000.0':
                rows0.append(r)
        rowsw.append({k: float(np.mean([w[k] for w in win])) for k in KEYS})
    print(f"\n{arm} ({len(rowsw)} seeds; window -40 ... 0 Myr, then 0 Myr)")
    for k in KEYS:
        vw = [r[k] for r in rowsw]; v0 = [r[k] for r in rows0]
        print(f"  {k:>4}: window {FMT[k].format(np.mean(vw))} (seeds {' '.join(FMT[k].format(v) for v in vw)});"
              f" 0 Myr {FMT[k].format(np.mean(v0))}; Earth {FMT[k].format(me[k])}")
