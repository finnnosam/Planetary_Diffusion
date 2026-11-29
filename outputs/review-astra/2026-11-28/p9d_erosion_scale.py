"""Review probe 9d (28 Nov): the scale of the erosion's per-step change on low land. Seed 1001, default PARAMS, threads
2, from -250 Myr, 40 steps; at the last 10 steps, on continental nodes within 200 m of sea level: median and p90 of
|erosion change| and of |round-trip change| (m per 1 Myr step), the lag-one correlation of the erosion change with its
eight neighbours' mean (negative: grid-scale alternation), and the share of its variance left after subtracting the
neighbours' mean. Also the same with erosion_substeps 16 (a numerics check: does the flicker shrink with the substep?).
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p9d_erosion_scale.py"""
import sys
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim

g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]


class Probe(PlateSim):
    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        z0 = self.z_last.copy()
        s = self.sea_level
        z1 = self.elevation(thick+e, self.world['sed']+dsed)
        self.sea_level = s
        prev = getattr(self, 'prev', None)
        if prev is not None and self.t > self.t_start+30:
            pz1, pcont = prev
            dz = z1-z0
            m = (np.abs(z0) < 200) & self.world['cont'] & (z0 != 0)
            nm = dz[nb].mean(1)
            rt = z0-pz1
            mm = m & pcont
            self.rec.append((np.median(np.abs(dz[m])), np.percentile(np.abs(dz[m]), 90), np.corrcoef(dz[m], nm[m])[0, 1],
                             np.var((dz-nm)[m])/np.var(dz[m]), np.median(np.abs(rt[mm])), np.percentile(np.abs(rt[mm]), 90),
                             np.mean(np.sign(pz1[mm]) != np.sign(z0[mm]))))
        self.prev = (z1, self.world['cont'].copy())
        return e, dsed


for sub in (4, 16):
    sim = Probe(g, seed=1001, t0=-250., params={'threads': 2, 'erosion_substeps': sub})
    sim.rec = []
    for s in range(40):
        sim.step()
    R = np.mean(sim.rec, 0)
    print(f'erosion_substeps {sub}: erosion |dz| p50 {R[0]:.1f} p90 {R[1]:.1f} m; lag-1 corr with neighbours {R[2]:+.2f}; variance left after neighbour mean {R[3]:.2f}; '
          f'round trip |dz| p50 {R[4]:.1f} p90 {R[5]:.1f} m; flipped in round trip {R[6]:.3f}', flush=True)
