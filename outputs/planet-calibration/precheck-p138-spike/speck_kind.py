"""Pass 138: what the spike census counts. For each spike node (continental, crust > every neighbour's + 20 km) in
every snapshot: how many of its neighbours are continental, its crust, its elevation against its snapshot's sea, and
whether it is a lone continental node (no continental neighbour: a one-node island or speck).
  python outputs/planet-calibration/precheck-p138-spike/speck_kind.py <sweep dir>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
g = CubeSphere(217)
ok = g.nbr >= 0
nb = np.where(ok, g.nbr, np.arange(g.size)[:, None])
for arm in sorted(p for p in Path(sys.argv[1]).iterdir() if p.is_dir() and p.name != 'reviews'):
    ncont = []; T = []; E = []
    for sd in sorted(arm.glob('seed*')):
        for s in sorted((sd/'snapshots').glob('t*.npz')):
            z = np.load(s); th = z['crust_thickness_m']; c = z['continental'].astype(bool); e = z['elevation_m']
            m = c & (th-th[nb].max(1) > 20e3)
            i = np.flatnonzero(m)
            ncont += list(((c[nb[i]]) & ok[i]).sum(1)); T += list(th[i]); E += list(e[i])
    ncont = np.array(ncont); T = np.array(T)/1e3; E = np.array(E)
    lone = ncont == 0
    print(f"{arm.name}: spike nodes {len(T)}; lone (no continental neighbour) {lone.mean():.2f}; continental neighbours "
          f"median {np.median(ncont):.0f}; crust p50/p90/max {np.percentile(T,50):.1f}/{np.percentile(T,90):.1f}/{T.max():.1f} km; "
          f"> 45 km {int((T>45).sum())}; elevation p50/max {np.median(E):.0f}/{E.max():.0f} m", flush=True)
