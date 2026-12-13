"""Observe the solver's actual collision bookings and reconstruct the spread by source."""
import sys
import numpy as np
from planet_tectonics.graphops import nearest_label
from planet_tectonics.crust_kernels import collision_kernel


def source_nodes(sim, incoming, delivered):
    g = sim.g
    src = incoming > 0
    recv = sim.world['cont'] | src
    j = g.nbr.clip(min=0)
    same = (g.nbr >= 0) & recv[:,None] & recv[j] & (sim.owner[:,None] == sim.owner[j])
    lab,d = nearest_label(np.where(src,np.arange(g.size),-1).astype(np.int64),g.nbr,
                          np.where(same,g.dist,1e30))
    weight = np.where(recv & (lab >= 0) & (d < 1e29), g.area*collision_kernel(d), 0.)
    use = weight > 0
    totals = np.bincount(lab[use],weights=weight[use],minlength=g.size)
    predicted = np.zeros_like(delivered)
    predicted[use] = incoming[lab[use]]*weight[use]/totals[lab[use]]
    alone = src & (totals == 0)
    lab[alone] = np.flatnonzero(alone)
    predicted[alone] = incoming[alone]
    np.testing.assert_allclose(delivered,predicted,rtol=1e-10,atol=.001)
    np.testing.assert_allclose(delivered.sum(),incoming.sum(),rtol=1e-10)
    return lab


class Delivery:
    def __init__(self, s, ids, ocean, directory):
        self.sim, self.out = s, directory
        self.spread = s._spread_collision
        self.ids = {p.id:int(k) for p,k in zip(s.plates,ids,strict=True)}
        # 1 = initially continental, 2 = initially dated ocean converted to continent.
        self.status = {p.id:np.where(p.mask & p.cont,1+ocean.astype(np.int8),0) for p in s.plates}
        s._spread_collision = self.observe

    def retain(self):
        for p in self.sim.plates:
            if p.id in self.status:
                self.status[p.id][~(p.mask & p.cont)] = 0

    def site(self,pid,index):
        return (self.ids.get(pid,-1),int(self.status[pid][index]) if pid in self.status else 0)

    def observe(self, incoming):
        return self.collect(incoming,sys._getframe(1).f_locals)

    def collect(self, incoming, caller):
        delivered = self.spread(incoming)
        if self.age not in (223,222,221):
            return delivered
        # Local to this probe. Read the exact live pass-one bookings before pass two
        # changes the plate columns. Avoid duplicating the hidden/consumed logic.
        s = self.sim
        self.retain()
        lab = source_nodes(s,incoming,delivered)
        donors = {}
        for p,wn,(cc,thick,sed) in zip(s.plates,caller['wns'],caller['booked'],strict=True):
            for i in np.flatnonzero(cc):
                v = (thick[i]+(sed[i] if s.p['continental_sediment'] else 0.))*s.g.area[i]
                donors.setdefault(wn[i],[]).append((*self.site(p.id,i),i,v))
        rows = []
        for j in np.flatnonzero(delivered > 0):
            origin = lab[j]
            assert incoming[origin] > 0 and s.owner[origin] == s.owner[j]
            dst = caller['idx'][s.owner_slot[j],j]
            receiver = self.site(s.owner[j],dst)
            parts = donors.get(origin,[])
            other = incoming[origin]-sum(r[-1] for r in parts)
            assert other >= -1.e-9*incoming[origin]
            if other > 0:
                parts = [*parts,(-1,0,-1,other)]
            for plate,status,i,v in parts:
                rows.append((j,origin,*receiver,dst,plate,status,i,delivered[j]*v/incoming[origin]/1e9))
        a = np.array(rows)
        np.testing.assert_allclose(np.bincount(a[:,0].astype(int),weights=a[:,-1],minlength=s.g.size),
                                   delivered/1e9,rtol=1e-8,atol=1.e-8)
        np.savez_compressed(self.out/f'input{self.age}.npz',rows=a)
        return delivered
