"""Pass 141 (journal 198's prediction): the share of ocean floor younger than 10 Myr, and the area of new crust per
snapshot, per seed, mean over the saved snapshots -40 ... 0 Myr; paired arm minus control.
  python outputs/planet-calibration/precheck-p141-coverage/young_floor.py <control arm> <arm>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
arms = [Path(a) for a in sys.argv[1:3]]
g = None
res = {}
for arm in arms:
    for sd in sorted(arm.glob('seed*')):
        vals = []
        for f in sorted((sd/'snapshots').glob('t*.npz')):
            t = float(f.stem[1:])
            if t < -40-1e-6:
                continue
            z = np.load(f)
            if g is None or g.size != z['continental'].size:
                g = CubeSphere(int(round(np.sqrt(z['continental'].size/6))))
            oc = ~z['continental']
            age = z['ocean_age_myr']
            a = g.area
            vals.append(((a*(oc & (age < 10))).sum()/(a*oc).sum(), a[z['new_crust']].sum()/1e6))
        res[(arm.name, sd.name)] = np.mean(vals, 0)
seeds = sorted({s for _, s in res})
for arm in arms:
    print(arm.name, ' '.join(f"{s}: {res[(arm.name, s)][0]:.4f} / {res[(arm.name, s)][1]:.0f}" for s in seeds),
          '(floor < 10 Myr share / new crust km2 per snapshot)')
d = np.array([res[(arms[1].name, s)]-res[(arms[0].name, s)] for s in seeds])
print(f"paired {arms[1].name} - {arms[0].name}: floor < 10 Myr share {d[:, 0].mean():+.4f} (sd {d[:, 0].std(ddof=1):.4f}; "
      f"per seed {np.round(d[:, 0], 4).tolist()}); new crust per snapshot {d[:, 1].mean():+.0f} km2 (sd {d[:, 1].std(ddof=1):.0f})")
