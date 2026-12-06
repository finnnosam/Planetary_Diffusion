"""Pass 149 (journal 207 §4): the plate measures of the Rift Table Sweep's prediction, per seed, arm B against A.

Continental splits over the run (rift events with a line kind: they crossed a continent), plates >= 1 Mkm^2 at 0 Myr
(the plate table), floor younger than 10 Myr at 0 Myr (Mkm^2, oceanic nodes), land concentration at 0 Myr (length of
the area-weighted mean unit vector of nodes above the snapshot's sea level; Earth 0.388, the ocean review).
  python outputs/planet-calibration/precheck-p149-first/plates_read.py <arm A dir> <arm B dir>"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere

g = CubeSphere(217)
A = g.area/1e12


def read(sd):
    st = json.loads((sd/'stats.json').read_text())
    splits = sum(1 for e in st['event_list'] if e['kind'] == 'rift' and 'line' in e)
    big = sum(1 for r in json.loads((sd/'snapshots'/'t+0000.0-plates.json').read_text()) if r['area_km2'] >= 1e6)
    with np.load(sd/'snapshots'/'t+0000.0.npz') as z:
        cont = z['continental'].astype(bool); age = z['ocean_age_myr'].astype(float)
        land = z['elevation_m'] > z['sea_level_m']
    young = float(A[(~cont) & np.isfinite(age) & (age < 10)].sum())
    conc = float(np.linalg.norm(np.average(g.xyz[land], axis=0, weights=A[land])))
    return {'splits': splits, 'plates_1mkm2': big, 'young_mkm2': young, 'concentration': conc}


a, b = map(Path, sys.argv[1:3])
seeds = sorted(p.name for p in a.glob('seed*') if (b/p.name/'stats.json').exists())
R = {s: (read(a/s), read(b/s)) for s in seeds}
for s, (x, y) in R.items():
    print(f"{s}: continental splits {x['splits']} -> {y['splits']}; plates >= 1 Mkm2 {x['plates_1mkm2']} -> "
          f"{y['plates_1mkm2']}; floor < 10 Myr {x['young_mkm2']:.1f} -> {y['young_mkm2']:.1f} Mkm2; land concentration "
          f"{x['concentration']:.3f} -> {y['concentration']:.3f}")
sa, sb = (sum(R[s][i]['splits'] for s in seeds) for i in (0, 1))
med = lambda i, k: float(np.median([R[s][i][k] for s in seeds]))
print(f"{len(seeds)} seeds: (1) continental splits B / A {sb/max(sa, 1):.2f} ({sa} -> {sb}); (3) plates >= 1 Mkm2 median "
      f"{med(0, 'plates_1mkm2'):.1f} -> {med(1, 'plates_1mkm2'):.1f} (paired median change "
      f"{np.median([R[s][1]['plates_1mkm2']-R[s][0]['plates_1mkm2'] for s in seeds]):+.1f}); (4) floor < 10 Myr median "
      f"{med(0, 'young_mkm2'):.1f} -> {med(1, 'young_mkm2'):.1f} Mkm2 ({med(1, 'young_mkm2')/med(0, 'young_mkm2')-1:+.1%}); "
      f"(8) land concentration median {med(0, 'concentration'):.3f} -> {med(1, 'concentration'):.3f} (Earth 0.388)")
