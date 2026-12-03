"""Pass 132 (journal 186): sub-sea basin count (pass 129's definition: closed depressions on the land side whose floor
reaches sea level, raw surface at 0 Myr) for any arms, per seed, with Earth's beside. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p132-column\\subsea_basins.py <arm> [<arm> ...]"""
import sys
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics.graphops import components

g = CubeSphere(217)


def subsea(z, valid):
    """As precheck-p129-basins/basins.py's basins(): depressions on the land side (not the connected deep ocean,
    above -200 m), deeper than 1 m below their spill; counted when the lowest node is at or below sea level."""
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    dep = ~ocean & valid & (z > -200) & (zf-z > 1.)
    lab = components(dep, g.nbr)
    if not (lab >= 0).any():
        return 0, 0
    idx = np.flatnonzero(lab >= 0); L = lab[idx]
    n = int(L.max()+1)
    fl = np.full(n, np.inf); np.minimum.at(fl, L, z[idx])
    return n, int((fl <= 0).sum())


zE = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
nE, sE = subsea(zE, ~ice_mask(g))
print(f'Earth: basins {nE}, sub-sea {sE}')
for arm in map(Path, sys.argv[1:]):
    cells = []
    for sd in sorted(arm.glob('seed*')):
        z = np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float)
        n, s = subsea(z, np.ones(g.size, bool))
        cells.append((sd.name, n, s))
    print(f'{arm.parent.name}/{arm.name}: ' + '; '.join(f'{c[0]} {c[2]} of {c[1]}' for c in cells)
          + f' | sub-sea mean {np.mean([c[2] for c in cells]):.0f}')
