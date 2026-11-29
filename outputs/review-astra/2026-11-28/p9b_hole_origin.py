"""Review probe 9b (28 Nov): as p9, but which stage makes each one-cell hole and each land-water flip. Seed 1001,
default PARAMS, threads 2, from -250 Myr. Per step: holes new after the erosion (not holes on the erosion's input);
holes new on the next step's erosion input (not holes after the last erosion: the return to the plate rasters, the next
composition, and that step's tectonics); and the land-water edges that change in each part.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9b_hole_origin.py [steps]"""
import sys
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

N = int(sys.argv[1]) if len(sys.argv) > 1 else 60
g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


def holes(z):
    land = z > 0
    return ~land & land[nb].all(1)


class Probe(PlateSim):
    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        z0 = self.z_last
        s = self.sea_level
        z1 = self.elevation(thick+e, self.world['sed']+dsed)
        self.sea_level = s
        h0, h1 = holes(z0), holes(z1)
        l0, l1 = z0 > 0, z1 > 0
        prev = getattr(self, 'prev', None)
        row = [self.t, int(h0.sum()), int(h1.sum()), int((h1 & ~h0).sum()), int((h0 & ~h1).sum()), int((l0 != l1).sum())]
        if prev is not None:
            ph, pl = prev
            row += [int((h0 & ~ph).sum()), int((ph & ~h0).sum()), int((l0 != pl).sum())]
        self.prev = (h1, l1)
        self.rec.append(row)
        return e, dsed


sim = Probe(g, seed=1001, t0=-250., params={'threads': 2})
sim.rec = []
for s in range(N):
    sim.step()
print('t | holes before / after erosion | erosion: made, filled | land<->water flips by erosion | round trip+tectonics since last erosion: holes made, filled | flips')
for r in sim.rec:
    print(' | '.join(str(x) if not isinstance(x, float) else f'{x:.0f}' for x in r))
R = np.array([r for r in sim.rec if len(r) == 9], float)[-30:]
print(f'last 30 steps, mean per step: erosion makes {R[:, 3].mean():.1f} holes, fills {R[:, 4].mean():.1f}, flips {R[:, 5].mean():.0f} nodes; '
      f'round trip makes {R[:, 6].mean():.1f}, fills {R[:, 7].mean():.1f}, flips {R[:, 8].mean():.0f} nodes')
