"""Review probe 9c (28 Nov): the shore's per-step flicker. Seed 1001, default PARAMS, threads 2, from -250 Myr. On
nodes within 200 m of sea level: the erosion's change (after - before, same step, same sea level) and the round trip's
change (next step's erosion input - this step's erosion output, i.e. the return to the plate rasters, the next
composition and that step's tectonics, and the sea level's move), their rms, and the correlation of the round trip's
change with the erosion's change at the same node (-1: the round trip undoes the erosion).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9c_shore_flicker.py [steps]"""
import sys
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

N = int(sys.argv[1]) if len(sys.argv) > 1 else 50
g = CubeSphere(217)


class Probe(PlateSim):
    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        z0 = self.z_last.copy()
        s = self.sea_level
        z1 = self.elevation(thick+e, self.world['sed']+dsed)
        self.sea_level = s
        prev = getattr(self, 'prev', None)
        if prev is not None:
            pz1, pde, ps, pcont = prev
            m = (np.abs(pz1) < 200) & pcont & self.world['cont']
            rt = z0-pz1
            self.rec.append((self.t, np.sqrt((pde[m]**2).mean()), np.sqrt((rt[m]**2).mean()), np.corrcoef(pde[m], rt[m])[0, 1],
                             s-ps, int(m.sum()), np.mean(np.sign(pz1[m]) != np.sign(z0[m]))))
        self.prev = (z1, z1-z0, s, self.world['cont'].copy())
        return e, dsed


sim = Probe(g, seed=1001, t0=-250., params={'threads': 2})
sim.rec = []
for s in range(N):
    sim.step()
print('t | rms erosion change m | rms round-trip change m | corr(round trip, erosion) | sea level move m | nodes | share flipped in the round trip')
for r in sim.rec:
    print(f'{r[0]:.0f} | {r[1]:.1f} | {r[2]:.1f} | {r[3]:+.2f} | {r[4]:+.1f} | {r[5]} | {r[6]:.3f}')
R = np.array(sim.rec)[-20:]
print(f'last 20 steps mean: rms erosion {R[:, 1].mean():.1f} m, rms round trip {R[:, 2].mean():.1f} m, corr {R[:, 3].mean():+.2f}')
