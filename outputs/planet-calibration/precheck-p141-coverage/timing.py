"""Pass 141: seconds per step and new crust per step under claim_rule 'nearest' and 'coverage' on a real start
(grid 217, seed 1038's start, 20 steps from -250 Myr, threads 2).
  python outputs/planet-calibration/precheck-p141-coverage/timing.py [steps]"""
import sys, glob, time
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
steps = int(sys.argv[1]) if len(sys.argv) > 1 else 20
g = CubeSphere(217)
for rule in ('nearest', 'coverage'):
    sim = PlateSim(g, seed=1038, t0=-250., params={'threads': 2, 'claim_rule': rule})
    t0 = time.time(); nc = []
    for _ in range(steps):
        sim.step(); nc.append(g.area[sim.new_crust].sum()/1e6)
    dt = (time.time()-t0)/steps
    print(f"{rule}: {dt:.2f} s per step; new crust per step mean {np.mean(nc):.0f} km2 (last 10 {np.mean(nc[-10:]):.0f}); "
          f"plates {len(sim.plates)}", flush=True)
