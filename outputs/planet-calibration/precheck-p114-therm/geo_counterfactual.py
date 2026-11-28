"""Pass 114: the prior for the frozen prediction. Pass 113's land counterfactual (column_split.py) extended to every
geography measure: on C's development snapshots (sweep-20261127-192554, window -40 ... 0 Myr), the continental
lithosphere term shifted uniformly by A - C of its continental area mean (same seed, same snapshot), the sea re-solved
for the same water volume over the fixed floor (no re-loading, no water-load change), then planet_reviews.geography's
measures on the shifted surface. Reported: paired shifted - C (the prior for the arm - control) beside the actual A - C.
Approximate: the arm's change is not uniform over the continent. Run from the repo root."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
sys.path.insert(0, 'outputs/planet-calibration/precheck-p113-lith')
import common as C
from column_split import sea_for_volume, ARMS, TAGS, SEEDS
from planet_reviews.geography import Geo, KEYS


def main():
    geo = Geo(C.graph())
    rows = {k: [] for k in ('C', 'cf', 'A')}
    extra = {k: [] for k in ('C', 'cf')}
    for s in SEEDS:
        acc = {k: [] for k in rows}
        ex = {k: [] for k in extra}
        for tag in TAGS:
            PA, PC = C.planet(s, tag, ARMS['A']), C.planet(s, tag, ARMS['C'])
            a, cont = PC['a'], PC['cont']
            dC = C.wmean(PA['cterm'][PA['cont']], PA['a'][PA['cont']])-C.wmean(PC['cterm'][cont], a[cont])
            z, sea = PC['zd'], PC['sea']
            V = float((a*np.maximum(sea-z, 0.)).sum())
            z1 = np.where(cont, z+dC, z)
            s1 = sea_for_volume(z1, a, V, sea-3000., sea+3000.)
            acc['C'].append(geo.measures(z-sea))
            acc['cf'].append(geo.measures(z1-s1))
            acc['A'].append(geo.measures(PA['zd']-PA['sea']))
            d30 = cont & (PC['tot'] >= 30)
            for k, zz in (('C', z), ('cf', z1)):
                ex[k].append({'d30_under': float(a[d30 & (zz < 0)].sum()/a[d30].sum()), 'shift': dC})
        for k in rows:
            rows[k].append({m: float(np.mean([r[m] for r in acc[k]])) for m in KEYS})
        for k in extra:
            extra[k].append({m: float(np.mean([r[m] for r in ex[k]])) for m in ('d30_under', 'shift')})
        print('seed', s, 'read', flush=True)
    print('\nwindow -40 ... 0 Myr, six development seeds; C, C shifted, A (means); paired shifted - C and A - C (sd)')
    for m in KEYS:
        c = np.array([r[m] for r in rows['C']]); f = np.array([r[m] for r in rows['cf']]); A = np.array([r[m] for r in rows['A']])
        d, dA = f-c, A-c
        sc = 100. if m == 'land' else 1.
        print(f'{m:15s} C {sc*c.mean():9.3f}  shifted {sc*f.mean():9.3f}  A {sc*A.mean():9.3f} | shifted - C {sc*d.mean():+8.3f} '
              f'({sc*d.std(ddof=1):.3f}; {int((d > 0).sum())} of 6 up) | A - C {sc*dA.mean():+8.3f} ({sc*dA.std(ddof=1):.3f})'
              f' | per seed ' + ' '.join(f'{sc*x:+.2f}' for x in d))
    u = np.array([r['d30_under'] for r in extra['C']]); u1 = np.array([r['d30_under'] for r in extra['cf']])
    sh = np.array([r['shift'] for r in extra['C']])
    print(f'crust >= 30 km under the datum: C {u.mean():.3f}, shifted {u1.mean():.3f} ({(u1-u).mean():+.3f}, sd {(u1-u).std(ddof=1):.3f})')
    print('shift by seed, m: ' + ' '.join(f'{x:+.0f}' for x in sh))


if __name__ == '__main__':
    main()
