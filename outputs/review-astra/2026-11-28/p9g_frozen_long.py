"""Review probe 9g (28 Nov, p9f with 80 frozen steps): do the one-cell holes and the erosion's grid-scale churn need moving plates? Seed 1001,
default PARAMS, threads 2: 40 steps from -250 Myr, then 20 more steps (a) as is, (b) with every plate's speed set to
zero after each motion update (the composition is then the identity, the round trip returns each world increment to
its own node). Per step after step 40: one-cell holes and islands, the erosion's median |change| on continental nodes
within 200 m of sea level and its lag-one correlation with the neighbours' mean.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9f_frozen_plates.py"""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


class Probe(PlateSim):
    freeze = False

    def _update_motion(self):
        super()._update_motion()
        if self.freeze:
            for pl in self.plates:
                pl.speed = 0.

    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        if self.t > self.t_start+40:
            z0 = self.z_last
            s = self.sea_level
            z1 = self.elevation(thick+e, self.world['sed']+dsed)
            self.sea_level = s
            dz = z1-z0
            m = (np.abs(z0) < 200) & self.world['cont']
            land = z1 > 0
            self.rec.append((int((~land & land[nb].all(1)).sum()), int((land & (~land[nb]).all(1)).sum()),
                             np.median(np.abs(dz[m])), np.corrcoef(dz[m], dz[nb].mean(1)[m])[0, 1]))
        return e, dsed


for freeze in (True,):
    sim = Probe(g, seed=1001, t0=-250., params={'threads': 2})
    sim.rec = []
    for s in range(120):
        if s == 40:
            sim.freeze = freeze
            if freeze:
                for pl in sim.plates:
                    pl.speed = 0.
        sim.step()
    R = np.array(sim.rec)
    print(f'frozen {freeze}: steps 41-120 holes {R[:, 0].astype(int).tolist()}', flush=True)
    print(f'   islands first/last 5 {R[:5, 1].mean():.0f} / {R[-5:, 1].mean():.0f}; erosion median |dz| first/last 5 {R[:5, 2].mean():.1f} / {R[-5:, 2].mean():.1f} m; '
          f'lag-1 corr first/last 5 {R[:5, 3].mean():+.2f} / {R[-5:, 3].mean():+.2f}', flush=True)
