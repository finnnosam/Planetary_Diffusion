"""Review probe 9e (28 Nov): is the low-land flicker the erosion's or the plate round trip's? Seed 1001, default
PARAMS, threads 2, 30 steps from -250 Myr; then 10 more steps with (a) erosion on, (b) erosion off. Each step: the
share of continental nodes within 200 m of sea level that cross it between consecutive steps' world surfaces (the
sea level held at the earlier step's), and the median |change|.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9e_no_erosion.py"""

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

g = CubeSphere(217)



for erosion in (True, False):
    sim = PlateSim(g, seed=1001, t0=-250., params={"threads": 2})
    for _ in range(30):
        sim.step()
    sim.p['erosion'] = erosion
    out = []
    z_prev = sim.elevation(); s_prev = sim.sea_level
    for _ in range(10):
        sim.step()
        s = sim.sea_level
        z = sim.elevation()+sim.sea_level-s_prev      # on the earlier sea level
        sim.sea_level = s
        m = (np.abs(z_prev) < 200) & sim.world['cont']
        out.append((np.mean(np.sign(z[m]) != np.sign(z_prev[m])), np.median(np.abs(z-z_prev)[m])))
        z_prev = sim.elevation(); s_prev = sim.sea_level
    o = np.mean(out, 0)
    print(f'erosion {erosion}: share of near-sea continental nodes crossing sea level per step {o[0]:.3f}, median |change| {o[1]:.1f} m', flush=True)
