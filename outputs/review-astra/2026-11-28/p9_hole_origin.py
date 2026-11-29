"""Review probe 9 (28 Nov): where in the step the one-cell holes appear. Replays seed 1001 (default PARAMS, threads 2)
from -250 Myr for N steps and counts one-cell holes and islands, and the land-water crossings, on (a) the elevation
the erosion starts from (after the composition, rifting, crust flow, subduction), (b) the elevation right after the
erosion (same step, before the return to the plate rasters), each step. If (a) >> (b), the plate-raster round trip
(return + next composition) makes them and the erosion repairs; if (b) >> (a), the erosion makes them.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9_hole_origin.py [steps]"""
import sys
import time
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

N = int(sys.argv[1]) if len(sys.argv) > 1 else 20
g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
i, k = np.where(g.axis & (np.arange(g.size)[:, None] < np.where(bad, -1, g.nbr)))
ei, ej = i, g.nbr[i, k]


def count(z):
    land = z > 0
    return (int((~land & land[nb].all(1)).sum()), int((land & (~land[nb]).all(1)).sum()),
            float((land[ei] != land[ej]).sum()/(g.area.sum()/1e12)), int((land & (z < 200)).sum()))


class Probe(PlateSim):
    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        z0 = self.z_last
        s = self.sea_level
        z1 = self.elevation(thick+e, self.world['sed']+dsed)
        self.sea_level = s
        self.rec.append((self.t, count(z0), count(z1)))
        return e, dsed


sim = Probe(g, seed=1001, t0=-250., params={'threads': 2})
sim.rec = []
t0 = time.time()
for s in range(N):
    sim.step()
print(f'{N} steps in {time.time()-t0:.0f} s')
print('t | before erosion: holes islands crossings lowland-nodes | after erosion: holes islands crossings lowland-nodes')
for t, a_, b_ in sim.rec:
    print(f'{t:.0f} | {a_[0]} {a_[1]} {a_[2]:.1f} {a_[3]} | {b_[0]} {b_[1]} {b_[2]:.1f} {b_[3]}')
