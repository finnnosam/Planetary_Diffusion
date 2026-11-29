"""Pass 120: read the six crust_budget_sub.py replays against rule.md (the subduction zone's rules). Run from the repo root."""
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

SUB = ['arc_cont', 'arc_ocean', 'forearc_erosion', 'floor_clamp', 'dock', 'shortening', 'backarc_ext']
P118 = [json.loads((HERE.parent/'precheck-p118-crust'/'runs'/f'crust_{s}_250.json').read_text()) for s in SEEDS]
print('\n=== the subduction term against pass 118 (same trajectories)')
for hi, lo in (('mid', 'low'), ('normal_35_45', 'thin_lt30')):
    Sn = np.array([sum(wmean(r, hi, k)-wmean(r, lo, k) for k in SUB) for r in runs])
    So = np.array([wmean(r, hi, 'subduction')-wmean(r, lo, 'subduction') for r in P118])
    print(f'  {hi} - {lo}: S {Sn.mean()/1e3:.3f} km (sem {Sn.std(ddof=1)/np.sqrt(6)/1e3:.3f}); pass 118 {So.mean()/1e3:.3f}; '
          f'largest seed difference {np.max(np.abs(Sn-So))/1e3:.3f} km')
    for k in sorted(SUB, key=lambda k: -np.mean([wmean(r, hi, k)-wmean(r, lo, k) for r in runs])):
        d = np.array([wmean(r, hi, k)-wmean(r, lo, k) for r in runs])
        print(f'    {k:16} {d.mean()/1e3:7.3f} km (sem {d.std(ddof=1)/np.sqrt(6)/1e3:.3f}) {100*d.mean()/Sn.mean():6.0f}% of S   '
              f'low {np.mean([wmean(r, lo, k) for r in runs])/1e3:6.2f}  {hi} {np.mean([wmean(r, hi, k) for r in runs])/1e3:6.2f} km')
print('\n=== each rule on continental crust over the run (world volume, km3/yr; six-seed mean, sd)')
for k in SUB:
    v = np.array([r['rates_cont_m3'][k]/1e9/250e6 for r in runs])
    print(f'  {k:16} {v.mean():7.3f} ({v.std(ddof=1):.3f})')
