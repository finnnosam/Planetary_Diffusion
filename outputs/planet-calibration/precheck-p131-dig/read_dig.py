r"""Pass 131: read dig_trace.py's runs against journal 184's rule. Each sub-sea basin at the end (pass 129's definition):
depth growth over the 40 frozen steps split into the kernel's part (K_rim - K_floor) and the conversion's part
(C_rim - C_floor), the rim the mean over the nodes adjacent to the basin outside it. Run from the repo root:
  .venv\Scripts\python.exe outputs\planet-calibration\precheck-p131-dig\read_dig.py"""
import json
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.graphops import components

R = Path(__file__).resolve().parent/'runs'
g = CubeSphere(217)
nb = g.nbr


def subsea_basins(z):
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    dep = ~ocean & (z > -200) & (zf-z > 1.)
    lab = components(dep, g.nbr)
    out = []
    for b in range(int(lab.max())+1 if (lab >= 0).any() else 0):
        nodes = np.flatnonzero(lab == b)
        f = nodes[np.argmin(z[nodes])]
        if z[f] > 0:
            continue
        nn = nb[nodes].ravel(); nn = nn[nn >= 0]
        rim = np.setdiff1d(np.unique(nn), nodes)
        out.append((f, rim))
    return out


pool = {'K': 0., 'C': 0., 'dd': 0., 'gap': 0.}
cshares = []
print('seed | sub-sea basins | depth growth, m (sum) | kernel part | conversion part | gap part | closure | conversion '
      'share | low continental nodes: mean K / C eroding, K / C depositing (m over 40 steps)')
for s in range(1001, 1007):
    d = np.load(R/f'dig_{s}.npz'); j = json.loads((R/f'dig_{s}.json').read_text())
    K, C, gap, z0, z1, cont = d['K'], d['C'], d['gap'], d['z_start'], d['z_end'], d['cont']
    bas = subsea_basins(z1)
    k = c = dd = gp = 0.
    for f, rim in bas:
        k += K[rim].mean()-K[f]; c += C[rim].mean()-C[f]; gp += gap[rim].mean()-gap[f]
        dd += (z1[rim].mean()-z1[f])-(z0[rim].mean()-z0[f])
    share = c/dd if dd else np.nan
    cshares.append(share)
    for key, v in (('K', k), ('C', c), ('dd', dd), ('gap', gp)):
        pool[key] += v
    low = cont & (np.abs(z0) < 200)
    ero = low & (K < 0); dep = low & (K > 0)
    print(f"{s} | {len(bas)} | {dd:.0f} | {k:+.0f} | {c:+.0f} | {gp:+.0f} | {(k+c+gp)/dd if dd else np.nan:.3f} | "
          f"{share:+.2f} | {K[ero].mean():+.1f} / {C[ero].mean():+.1f}, {K[dep].mean():+.1f} / {C[dep].mean():+.1f} "
          f"(identical before freeze {all(j['identical_before_freeze'].values())})")
cs = np.array(cshares); ks = 1-cs
P = pool['C']/pool['dd']
print(f"\npooled: conversion share {P:+.2f}, kernel share {pool['K']/pool['dd']:+.2f}, gap {pool['gap']/pool['dd']:+.2f} "
      f"(closure {(pool['K']+pool['C']+pool['gap'])/pool['dd']:.3f})")
if P >= .5 and (cs >= .3).sum() >= 5:
    print('rule: the conversion carries the digging')
elif 1-P >= .5 and (ks >= .3).sum() >= 5:      # the kernel's share is the rest (journal 184)
    print('rule: the kernel carries the digging')
else:
    print('rule: neither carries it')
