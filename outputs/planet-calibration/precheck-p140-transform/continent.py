"""Pass 140 (reported, outside journal 197's written rule): pure shear between two all-continental hemispheres
(35 km crust). Continental area lost per step (gaps become new ocean crust), one-node ocean holes inside the
continent, and the crust volume the plates lose (fixture.py's setup and step; oblique axes, 3 cm/yr a side).
  python outputs/planet-calibration/precheck-p140-transform/continent.py [steps]"""
import sys, runpy
from pathlib import Path
steps = int(sys.argv[1]) if len(sys.argv) > 1 else 10
sys.argv = [sys.argv[0], '217', '0', '3']
F = runpy.run_path(str(Path(__file__).with_name('fixture.py')), run_name='fixture')
import numpy as np
from planet_grid import fields
g, a = F['g'], F['a']
th = 3e-2*1e6/g.radius
for raw in ((0, 0, 1), (1, 2, 3), (2, -3, 1)):
    axis = np.array(raw, float)/np.linalg.norm(raw)
    sim = F['setup'](axis)
    for pl in sim.plates:
        pl.cont[:] = pl.mask; pl.thick[:] = 35e3; pl.therm[:] = -100.
    sim.compose_from_plates()
    vol0 = sum(float((pl.thick*a*pl.mask).sum()) for pl in sim.plates)
    rots = [fields.rotation(axis, th), fields.rotation(axis, -th)]
    lost = []
    for s in range(steps):
        F['step'](sim, rots)
        lost.append(a[~sim.world['cont']].sum()/1e6)
    oc = ~sim.world['cont']
    nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
    holes = oc & ~oc[nb].any(1)
    vol1 = sum(float((pl.thick*a*pl.mask).sum()) for pl in sim.plates)
    print(f"{raw}: ocean area inside the continent after steps 1,5,{steps}: {[round(lost[i]) for i in (0, 4, steps-1)]} km2; "
          f"one-node holes at the end {int(holes.sum())}; plate crust volume {(vol1-vol0)/1e9:+.0f} km3 "
          f"({(vol1-vol0)/vol0*100:+.3f}%)", flush=True)
