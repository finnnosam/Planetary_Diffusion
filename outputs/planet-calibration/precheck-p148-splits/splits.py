"""Pass 148 (journal 205): the continental splits of a replayed run (its own params) and the rifted margin they book.
For every split split_rule 'earth' makes across a continent: time, the margin the rule booked (the candidate line's
continental margin, both sides, km: _split_margin_km, the rate's denominator), the line kind, and the two halves'
areas. The rifted-margin production instrument (planet_reviews.rift_production) is read on the run's own snapshots
(rift_read.py), so the margin the splits booked can be set against the margin the instrument reads, bin by bin.
  python outputs/planet-calibration/precheck-p148-splits/splits.py <seed dir> [t_end]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim


sd = Path(sys.argv[1]); t_end = float(sys.argv[2]) if len(sys.argv) > 2 else 0.
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
SPLITS = []
orig_split = sim.split
orig_margin = sim._split_margin_km
last_L = {'L': 0.}


def margin(own, lab):
    L = orig_margin(own, lab); last_L['L'] = L
    return L


def split(pl, side, speed, kind, *a, **k):
    area0 = float(g.area[sim.owner == pl.id].sum())/1e12
    L = last_L['L']; last_L['L'] = 0.                 # the rule's margin: the last call before this split
    r = orig_split(pl, side, speed, kind, *a, **k)
    if r is not None and kind == 'rift':
        SPLITS.append({'t': sim.t, 'L_km': L, 'area_mkm2': area0, 'ev': sim.events[-1]})
    return r


sim._split_margin_km, sim.split = margin, split
while sim.t < t_end-1e-6:
    sim.step()
for s_ in SPLITS:                                       # the rule writes the line kind after split() returns
    ev = s_.pop('ev'); s_['new_mkm2'] = float(ev.get('area_mkm2', 0.)); s_['line'] = ev.get('line', '-')
out = {'seed': sd.name, 'splits': SPLITS}
(Path(__file__).parent/f'splits-{sd.name}.json').write_text(json.dumps(out, indent=1))
c = [s for s in SPLITS if s['line'] != '-']
late = [s for s in c if s['t'] > -100]
print(f"{sd.name}: {len(c)} continental splits ({len(late)} after -100 Myr), booked margin {sum(s['L_km'] for s in c)/1e3:.0f}k km "
      f"({sum(s['L_km'] for s in late)/1e3:.0f}k after -100); median margin per split {np.median([s['L_km'] for s in c]) if c else 0:.0f} km; "
      f"ocean-only splits {len(SPLITS)-len(c)}")
