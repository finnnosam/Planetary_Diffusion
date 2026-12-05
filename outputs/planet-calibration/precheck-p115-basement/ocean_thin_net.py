"""Pass 115: the basement check as it was meant (replaces precheck-p112-transfer/ocean_thin.py as a veto). Oceanic crust
below ocean_thick_m (7 km) in the saved snapshots, read against what the run books for it: the subaerial erosion of
normal oceanic crust (`ocean_crust_eroded_subaerial_normal_m3`, ocean_crust_erosion's cut on oceanic crust standing
above sea) and the return's own terms (`return_shortfall_thick_m3`, `return_thick_clamped_m3`,
`return_unplaced_thick_m3`). stats.json's present.erosion_totals_km3 are km^3 totals although the keys end in _m3.
Veto: per seed, the largest snapshot deficit below 7 km is at most the booked erosion of normal oceanic crust (the
unbooked part is zero within 1 km^3), and the return's clamp is zero. The veto counts the subaerial erosion of normal
oceanic crust only. Pass 144 (journal 201): runs from pass 144 on also book the erosion of normal oceanic crust under
the sea (`ocean_crust_eroded_submerged_normal_m3`); each seed's line reports it and the reading that would count it
('with under-sea erosion'), which is not the veto unless the user adopts it.
Usage (repo root): python ocean_thin_net.py <arm folder> [<arm folder> ...]"""
import json
import sys
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere

g = CubeSphere(217)
a = g.area
fail = False
for arm in sys.argv[1:]:
    print(Path(arm).name)
    for sd in sorted(Path(arm).glob('seed*')):
        mins, bad, worst = [], 0, 0.
        snaps = sorted(f for f in (sd/'snapshots').glob('t*.npz') if not f.name.endswith('-plates.npz'))
        for f in snaps:
            with np.load(f) as d:
                oc = ~d['continental']
                T = d['crust_thickness_m'][oc].astype(float)
            mins.append(T.min())
            if (T < 6999).any():
                bad += 1
                worst = max(worst, float((np.clip(7000-T, 0, None)*a[oc]).sum())/1e9)
        e = json.loads((sd/'stats.json').read_text())['present']['erosion_totals_km3']
        eros = -float(e.get('ocean_crust_eroded_subaerial_normal_m3', 0.))
        under = -float(e.get('ocean_crust_eroded_submerged_normal_m3', 0.))   # pass 144; absent (0) in older runs
        clamp = float(e.get('return_thick_clamped_m3', 0.))
        short = float(e.get('return_shortfall_thick_m3', 0.))
        unbooked = max(worst-eros, 0.)
        ok = unbooked <= 1. and clamp <= 0.
        fail |= not ok
        print(f'  {sd.name}: thinnest oceanic node {min(mins):.0f} m, snapshots below 6,999 m {bad}, largest deficit '
              f'{worst:.1f} km3 | booked: subaerial erosion of normal oceanic crust {eros:.1f} (under the sea {under:.1f}; '
              f'unbooked with under-sea erosion {max(worst-eros-under, 0.):.1f}), return shortfall '
              f'{short:.1f}, clamp {clamp:.1f} km3 | unbooked {unbooked:.1f} km3 -> {"pass" if ok else "FAIL"}')
print('basement veto:', 'FAIL' if fail else 'pass')
