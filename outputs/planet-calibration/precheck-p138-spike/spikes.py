"""Pass 138: single-node crust spikes, continental nodes whose crust exceeds every neighbour's by > 20 km, in every
saved snapshot of every arm and seed of the given sweeps: the number of snapshots with one, the spike-node count, the
thickest and the highest.
  python outputs/planet-calibration/precheck-p138-spike/spikes.py <sweep dir> [<sweep dir> ...]"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
g = CubeSphere(217)
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
for S in sys.argv[1:]:
    for arm in sorted(p for p in Path(S).iterdir() if p.is_dir() and p.name != 'reviews'):
        for sd in sorted(arm.glob('seed*')):
            hits = []; nodes = 0; thickest = 0.; highest = -1e9
            for s in sorted((sd/'snapshots').glob('t*.npz'), key=lambda s: float(s.stem[1:])):
                z = np.load(s); T = z['crust_thickness_m']; e = z['elevation_m']
                ex = T-T[nb].max(1)
                m = z['continental'].astype(bool) & (ex > 20e3)
                if m.any():
                    i = np.flatnonzero(m)[np.argmax(e[m])]
                    nodes += int(m.sum()); thickest = max(thickest, float(T[m].max())); highest = max(highest, float(e[m].max()))
                    hits.append(f"{s.stem}:{m.sum()} ({T[i]/1e3:.0f} km, +{ex[i]/1e3:.0f}, {e[i]:.0f} m)")
            print(f"{arm.name} {sd.name}: snapshots with a spike {len(hits)}, spike nodes {nodes}, thickest {thickest/1e3:.1f} km,"
                  f" highest {highest:.0f} m", flush=True)
