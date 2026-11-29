"""Pass 116 Part A (rule.md): the crystalline continent's volume change by booked term per interval, from a run's
stats.json series (cumulative km^3 every Myr, whatever the key says). Usage (repo root):
  python book_long.py <seed folder> [<seed folder> ...] [--step 50]"""
import json
import sys
from pathlib import Path

import numpy as np

YR = 1e6
LEDGER = ('new_nodes', 'holes', 'increments', 'collision_out', 'cont_subducted', 'backarc', 'arc_continent', 'pieces',
          'merge')
EROS = {'crystalline_erosion': 'continental_crust_eroded_m3', 'trench_on_continents': 'subduction_on_continents_m3',
        'sediment_accreted': 'sediment_accreted_m3', 'collision_sediment': 'collision_sediment_to_crust_m3',
        'volcanic': 'volcanic_added_m3', 'arcs_docked': 'arc_accreted_on_continent_m3',
        'foundered': 'eclogite_foundered_m3', 'collision_unread': 'collision_volume_unread_m3'}
SIGN = {'foundered': -1., 'collision_unread': -1.}


def rows(stats, step):
    S = {round(r['time_myr']): r for r in stats['series']}
    ts = sorted(S)
    t0 = ts[0]
    out = []
    for a in range(t0, ts[-1], step):
        b = min(a+step, ts[-1])
        ra, rb = S[a], S[b]
        dt = (b-a)*YR
        r = {'from': a-t0, 'to': b-t0, 'net_world': (rb['continental_volume_km3']-ra['continental_volume_km3'])/dt,
             'area_frac': rb['continental_fraction']}
        for k in LEDGER:
            r['L.'+k] = (rb['crust_ledger_km3'].get(k, 0.)-ra['crust_ledger_km3'].get(k, 0.))/dt
        r['ledger_sum'] = sum(r['L.'+k] for k in LEDGER)
        for k, key in EROS.items():
            r['E.'+k] = SIGN.get(k, 1.)*(rb['erosion_totals_km3'].get(key, 0.)-ra['erosion_totals_km3'].get(key, 0.))/dt
        out.append(r)
    return out


def main():
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    step = int(sys.argv[sys.argv.index('--step')+1]) if '--step' in sys.argv else 50
    args = [x for x in args if x != str(step)]
    for d in args:
        st = json.loads((Path(d)/'stats.json').read_text())
        R = rows(st, step)
        print(f'\n{d}: km^3/yr per interval (elapsed Myr); world continental volume net, plate ledger by part, and the '
              f'erosion totals (inside "increments")')
        keys = ['net_world', 'ledger_sum']+['L.'+k for k in LEDGER]+['E.'+k for k in EROS]
        print('interval  '+' '.join(f'{k.split(".")[-1][:11]:>11s}' for k in keys)+'  cont.frac')
        for r in R:
            print(f'{r["from"]:4.0f}-{r["to"]:<4.0f} '+' '.join(f'{r[k]:11.3f}' for k in keys)+f'  {r["area_frac"]:.3f}')
        for lo, hi in ((0, 250), (250, 500), (500, 750), (750, 1000)):
            sel = [r for r in R if r['from'] >= lo and r['to'] <= hi]
            if len(sel) < 1 or sel[-1]['to'] != hi:
                continue
            m = {k: float(np.mean([r[k] for r in sel])) for k in keys}
            print(f'mean {lo}-{hi}: '+' '.join(f'{k.split(".")[-1]} {m[k]:+.3f}' for k in keys))


if __name__ == '__main__':
    main()
