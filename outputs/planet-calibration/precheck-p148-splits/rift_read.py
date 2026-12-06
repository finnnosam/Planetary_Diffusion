"""Pass 148 (journal 205): the rifted margin the instrument reads against the margin the 'earth' splits booked and
against Earth's production for the planet's continent, per 10 Myr bin over -150 ... 0 Myr; plate births and deaths.
Needs splits-seed<s>.json from splits.py.
  python outputs/planet-calibration/precheck-p148-splits/rift_read.py <arm dir> [seeds]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_reviews import rift_production as RP
from planet_reviews.crust_review import run_params
from planet_tectonics.breakup import production_per_mkm2

HERE = Path(__file__).parent
arm = Path(sys.argv[1])
seeds = [int(s) for s in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(1001, 1007))
g = CubeSphere(217)
sp = float(np.sqrt(g.area.mean()))
T = list(range(-140, 1, 10))
med = {'instrument / booked': [], 'booked / Earth': [], 'instrument / Earth': []}
for s in seeds:
    sd = arm/f'seed{s}'
    p = run_params(sd)
    sp_json = json.loads((HERE/f'splits-seed{s}.json').read_text())['splits']
    cont = [x for x in sp_json if x['L_km'] > 0]
    inst = bk = ea = 0.
    rows = []
    for t in T:
        with np.load(sd/'snapshots'/f't{t:+07.1f}.npz') as z:
            r, _, A, _ = RP.production(z, g, p, sp)
        b = sum(x['L_km'] for x in cont if t-10 < x['t'] <= t)
        e = production_per_mkm2(t-5+250)*A*10
        inst += r; bk += b; ea += e
        rows.append(f"{t:+5d}: instrument {r:6.0f}, booked {b:6.0f}, Earth for this continent {e:6.0f} km")
    st = json.loads((sd/'stats.json').read_text())
    ev = [e for e in st['event_list'] if -150 < e['t'] <= 0]
    n0 = next(x['plates'] for x in st['series'] if x['time_myr'] == -150)
    n1 = st['series'][-1]['plates']
    births = sum(e['kind'] in ('rift', 'detach', 'subduction initiation') for e in ev)
    merges = sum(e['kind'] == 'merge' for e in ev)
    late = [x for x in cont if x['t'] > -150]
    print(f"seed {s} (-150 ... 0 Myr): instrument {inst/1e3:.0f}k km, booked {bk/1e3:.0f}k km in {len(late)} continental "
          f"splits (median {np.median([x['L_km'] for x in late]) if late else 0:.0f} km, new plate median "
          f"{np.median([x['new_mkm2'] for x in late]) if late else 0:.1f} Mkm2), Earth for this continent {ea/1e3:.0f}k km; "
          f"plates {n0} -> {n1}: births {births} (ocean-only rifts {sum(1 for x in sp_json if x['L_km'] == 0 and x['t'] > -150)}), "
          f"merges {merges}, gone otherwise {n0+births-merges-n1}")
    for line in rows:
        print('   '+line)
    med['instrument / booked'].append(inst/max(bk, 1e-9)); med['booked / Earth'].append(bk/ea); med['instrument / Earth'].append(inst/ea)
print('six-seed medians: ' + ', '.join(f"{k} {np.median(v):.2f} ({', '.join(f'{x:.2f}' for x in v)})" for k, v in med.items()))
