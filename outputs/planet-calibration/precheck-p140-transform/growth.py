"""Pass 140: does the crust pure shear resets keep growing? Area of crust younger than the fixture after each step,
and its age distribution at the end (fixture.py's setup and step; oblique axes, 3 cm/yr a side).
  python outputs/planet-calibration/precheck-p140-transform/growth.py [steps]"""
import sys, runpy
steps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
sys.argv = [sys.argv[0], '217', '0', '3']
F = runpy.run_path(str(__import__('pathlib').Path(__file__).with_name('fixture.py')), run_name='fixture')   # setup / step
import numpy as np
from planet_grid import fields
g, a = F['g'], F['a']
th = 3e-2*1e6/g.radius
for raw in ((1, 2, 3), (2, -3, 1)):
    axis = np.array(raw, float)/np.linalg.norm(raw)
    sim = F['setup'](axis)
    rots = [fields.rotation(axis, th), fields.rotation(axis, -th)]
    ys = []
    for s in range(steps):
        F['step'](sim, rots)
        ys.append(a[sim.world['born'] > 0].sum()/1e6)
    age = sim.t-sim.world['born'][sim.world['born'] > 0]
    side = g.xyz@axis
    young = sim.world['born'] > 0
    if not young.any():
        print(f"{raw}: young after steps 1,5,10,20,30: {[round(ys[i]) for i in (0, 4, 9, 19, steps-1)]} km2; none at the end", flush=True)
        continue
    print(f"{raw}: young after steps 1,5,10,20,30: {[round(ys[i]) for i in (0, 4, 9, 19, steps-1)]} km2; "
          f"ages at the end p50 {np.median(age):.0f}, max {age.max():.0f} Myr; strip half-width (p95 of distance to the "
          f"boundary) {np.percentile(np.abs(np.arcsin(np.clip(side[young], -1, 1)))*g.radius/1e3, 95):.0f} km", flush=True)
