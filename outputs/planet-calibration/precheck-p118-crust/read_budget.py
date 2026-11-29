"""Pass 118: read the six crust_budget.py replays against rule.md. Run from the repo root."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEEDS = range(1001, 1007)
runs = [json.loads((HERE/'runs'/f'crust_{s}_250.json').read_text()) for s in SEEDS]
ACC, KINDS = runs[0]['ACC'], runs[0]['KINDS']
TERMS = [f'origin_{k}' for k in KINDS]+ACC


def wmean(r, sl, key):
    return float(np.mean([r['reads'][t][sl][key] for t in r['reads']]))


print('integrity')
for r in runs:
    c = r['check']; ident = r['identical_to_sweep']
    print(f"  {r['seed']}: identical {sum(ident.values())} of {len(ident)} saved epochs; window reads {len(r['reads'])}; "
          f"dthick mismatch {c['dthick_mismatch_max_m']:.2e} m; other {c['other_m3']/1e9:.0f} km3 (abs {c['other_abs_m3']/1e9:.0f}); "
          f"return abs {c['return_abs_m3']/1e9:.0f} km3; Tref {r['Tref_m']/1e3:.2f} km")
for sl in ('low', 'mid', 'high', 'thin_lt30', 'normal_35_45'):
    print(f'\n{sl}: window means (six-seed mean, sd)')
    keys = (['coverage', 'T_world'] if sl in ('low', 'mid', 'high') else ['area_share_of_land'])+['T', 'Tor_dev']+TERMS+[f'share_{k}' for k in KINDS]+['tor_new']
    for k in keys:
        v = np.array([wmean(r, sl, k) for r in runs])
        sc = 1e3 if k.startswith(('T', 'origin', 'Tor')) or k in ACC else 1.
        print(f'  {k:18} {v.mean()/sc:9.3f} ({v.std(ddof=1)/sc:7.3f})' + ('  km' if sc == 1e3 else ''))
for hi, lo in (('mid', 'low'), ('normal_35_45', 'thin_lt30'), ('high', 'mid')):
    D = np.array([wmean(r, hi, 'T')-wmean(r, lo, 'T') for r in runs])
    print(f'\ncontrast {hi} - {lo} of parcel T: D {D.mean()/1e3:.2f} km (sem {D.std(ddof=1)/np.sqrt(6)/1e3:.2f}); '
          f'world T {np.mean([wmean(r, hi, "T_world")-wmean(r, lo, "T_world") for r in runs])/1e3 if hi in ("mid", "high") else float("nan"):.2f} km')
    rows = []
    for k in TERMS:
        d = np.array([wmean(r, hi, k)-wmean(r, lo, k) for r in runs])
        rows.append((k, d.mean(), d.std(ddof=1)/np.sqrt(6), d))
    tot = sum(x[1] for x in rows)
    for k, m, se, d in sorted(rows, key=lambda x: -x[1]):
        print(f'  {k:18} {m/1e3:7.2f} km (sem {se/1e3:5.2f}) {100*m/D.mean():6.0f}% of D   per seed ' + ' '.join(f'{x/1e3:.1f}' for x in d))
    print(f'  terms sum {tot/1e3:.2f} km against D {D.mean()/1e3:.2f}')
