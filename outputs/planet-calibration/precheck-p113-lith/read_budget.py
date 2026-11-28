"""Pass 113 (rule.md, Stage 2): read the twelve lith_budget.py replays against the rule. Run from the repo root."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEEDS = list(range(1001, 1007))
CAUSES = ['cooling', 'mixing', 'rift_new', 'rift_stretch', 'backarc_stretch', 'belt_thicken', 'found_arc_found',
          'found_arc_arc', 'floor_conv', 'coll_thicken', 'belt_reset', 'other', 'selection']
GROUPS = {'mixing + display': ['mixing', 'display'], 'thickening (belt + collision)': ['belt_thicken', 'coll_thicken'],
          'stretching and resets': ['rift_new', 'rift_stretch', 'backarc_stretch', 'found_arc_found', 'found_arc_arc',
                                    'belt_reset'],
          'selection': ['selection'], 'cooling': ['cooling'], 'floor conversion': ['floor_conv'], 'other': ['other']}


def load(arm, s):
    return json.loads((HERE/'runs'/f'budget_{arm}_{s}_250.json').read_text())


def main():
    R = {arm: {s: load(arm, s) for s in SEEDS} for arm in ('A', 'C')}
    print('Integrity: identical to the sweep at 0 Myr (elevation, lithosphere age); A mixing mismatches')
    ok = True
    for arm in R:
        for s in SEEDS:
            r = R[arm][s]
            idn = r['identical_to_sweep']
            good = idn is not None and all(idn.values()) and (arm == 'C' or r['mixing_mismatch_nodes_A'] == 0)
            ok &= good
            print(f'  {arm} {s}: {idn} mismatches {r["mixing_mismatch_nodes_A"]} {"ok" if good else "VOID"}')
    print('  stage', 'readable' if ok else 'VOID: not read')

    def val(arm, s, c):
        r = R[arm][s]
        if c == 'display':
            return r['rows'][-1]['display_km']
        return r['cum'][c]
    print('\nCumulative change of the plates\' continental mean L over 250 Myr, km (six-seed mean; sd); m on dry land = -10.753 x km')
    print(f'  {"cause":18s} {"A":>14s} {"C":>14s} {"C - A":>16s}  seeds C > A')
    E = np.zeros(len(SEEDS))
    ec = {}
    for c in CAUSES+['display']:
        va = np.array([val('A', s, c) for s in SEEDS]); vc = np.array([val('C', s, c) for s in SEEDS])
        d = vc-va; ec[c] = d
        E += d
        print(f'  {c:18s} {va.mean():+8.2f} ({va.std(ddof=1):4.2f}) {vc.mean():+8.2f} ({vc.std(ddof=1):4.2f}) {d.mean():+9.2f} ({d.std(ddof=1):4.2f})  {int((d > 0).sum())}')
    for arm in R:
        st = np.array([R[arm][s]['start_mean_L_km'] for s in SEEDS]); en = np.array([R[arm][s]['end_mean_L_km'] for s in SEEDS])
        wm = np.array([R[arm][s]['rows'][-1]['world_mean_L_km'] for s in SEEDS])
        print(f'  {arm}: plates mean L start {st.mean():.2f}, end {en.mean():.2f}; world mean L at 0 Myr {wm.mean():.2f} km')
    print(f'\n  E (C - A of the end world mean L, = sum of every cause and the display) {E.mean():+.2f} km (sd {E.std(ddof=1):.2f}); '
          f'{-10.753*E.mean():+.0f} m on dry land')
    print('\n  "other" against the largest cause per arm (band <= 10%):')
    for arm in R:
        m = {c: np.mean([abs(val(arm, s, c)) for s in SEEDS]) for c in CAUSES if c not in ('other', 'selection')}
        o = np.mean([abs(val(arm, s, 'other')) for s in SEEDS])
        print(f'    {arm}: other {o:.3f} km, largest {max(m, key=m.get)} {max(m.values()):.2f} km -> {o/max(m.values()):.1%}')
    print('\nRULE: groups as shares of E (paired, six-seed mean of the group / mean E)')
    for gname, cs in GROUPS.items():
        gv = sum(ec[c] for c in cs)
        print(f'  {gname:32s} {gv.mean():+7.2f} km (sd {gv.std(ddof=1):4.2f})  share {gv.mean()/E.mean():+.2f}')
    print('\nTime course, six-seed mean C - A, km (cumulative causes; display at the time):')
    ts = [r['t'] for r in R['A'][SEEDS[0]]['rows']]
    keys = ['mixing', 'display', 'cooling', 'belt_thicken', 'coll_thicken', 'backarc_stretch', 'belt_reset', 'rift_stretch', 'selection']
    print('  t      ' + ' '.join(f'{k[:12]:>12s}' for k in keys) + '   world L A / C')
    for i, t in enumerate(ts):
        if int(t) % 50 and t != ts[-1]:
            continue
        row = []
        for k in keys:
            kk = 'display_km' if k == 'display' else f'cum_{k}'
            row.append(np.mean([R['C'][s]['rows'][i][kk]-R['A'][s]['rows'][i][kk] for s in SEEDS]))
        wa = np.mean([R['A'][s]['rows'][i]['world_mean_L_km'] for s in SEEDS]); wc = np.mean([R['C'][s]['rows'][i]['world_mean_L_km'] for s in SEEDS])
        print(f'  {t:6.0f} ' + ' '.join(f'{v:+12.2f}' for v in row) + f'   {wa:.1f} / {wc:.1f}')


if __name__ == '__main__':
    main()
