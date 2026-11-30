r"""Pass 130: read churn_trace.py's runs against journal 183's rule (pass 129's basin definition). Run from the repo
root:  .venv\Scripts\python.exe outputs\planet-calibration\precheck-p130-churn\read_churn.py"""
import json
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.graphops import components

HERE = Path(__file__).resolve().parent
R = HERE/'runs'
REF = Path('outputs/planet-calibration/sweep-20261129-132032/isolated_hidden-keep')
NE = 32                                                  # Earth's sub-sea basins (pass 129)
g = CubeSphere(217)


def subsea(z):
    """Pass 129's sub-sea basins: count, and how many are one cell."""
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    dep = ~ocean & (z > -200) & (zf-z > 1.)
    lab = components(dep, g.nbr)
    idx = np.flatnonzero(lab >= 0); L = lab[idx]
    if not idx.size:
        return 0, 0
    o = np.lexsort((z[idx], L)); first = o[np.r_[0, np.flatnonzero(np.diff(L[o]))+1]]
    size = np.bincount(L)
    sub = z[idx[first]] <= 0
    return int(sub.sum()), int((sub & (size == 1)).sum())


N = {}
print('seed | N at -40 Myr (sweep) | M0 (moving, sweep 0 Myr) | F0 | F1 erosion off | F2 bedrock threshold | F3 local Airy '
      '| one-cell sub-sea M0 / F0 / F1 / F2 / F3 | identical before freeze | churn median |dz| F0 / F1 / F2 / F3, m')
for s in range(1001, 1007):
    row = {}
    row['-40'] = subsea(np.load(REF/f'seed{s}'/'snapshots'/'t-0040.0.npz')['elevation_m'].astype(float))
    row['M0'] = subsea(np.load(REF/f'seed{s}'/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float))
    idn, ch = [], []
    for arm in ('F0', 'F1', 'F2', 'F3'):
        row[arm] = subsea(np.load(R/f'z_{s}_{arm}.npz')['elevation_m'].astype(float))
        j = json.loads((R/f'churn_{s}_{arm}.json').read_text())
        idn.append(all(j['identical_to_sweep_before_freeze'].values()))
        ch.append(np.median(j['churn_median_abs_dz_m']))
    N[s] = row
    print(f"{s} | {row['-40'][0]} | {row['M0'][0]} | {row['F0'][0]} | {row['F1'][0]} | {row['F2'][0]} | {row['F3'][0]} | "
          + ' / '.join(str(row[k][1]) for k in ('M0', 'F0', 'F1', 'F2', 'F3'))
          + f" | {all(idn)} | " + ' / '.join(f'{c:.1f}' for c in ch))


def reading(num, den):
    per = np.array([num(N[s])/den(N[s]) if den(N[s]) else np.nan for s in N])
    pooled = sum(num(N[s]) for s in N)/sum(den(N[s]) for s in N)
    return pooled, per


out = {}
out['composition'] = reading(lambda r: r['M0'][0]-r['F0'][0], lambda r: r['M0'][0]-NE)
for k, lab in (('F1', 'erosion off'), ('F2', 'bedrock threshold'), ('F3', 'local Airy')):
    out[lab] = reading(lambda r, k=k: r['F0'][0]-r[k][0], lambda r: r['F0'][0]-NE)
print()
for lab, (pooled, per) in out.items():
    carries = pooled >= .5 and (per >= .3).sum() >= 5
    print(f'{lab:18s}: pooled {pooled:+.2f}; per seed ' + ' '.join(f'{x:+.2f}' for x in per)
          + ('  -> carries' if carries else ''))
