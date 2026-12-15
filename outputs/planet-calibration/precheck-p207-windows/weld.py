"""Dissect the two simultaneous retirements and check the second birth control."""
import numpy as np
from planet_grid.fields import nearest_nodes
from scripts.earth_windows import ROOT, OUT, CACHE, Driven, forced, digest
from scripts.earth_event_atlas import save
from birth import inventory


def ocean(g, p, ids):
    a = g.area[ids]/1e9
    return np.array([a.sum()*1e3, a@p.thick[ids], a@p.sed[ids]])


class Audit(Driven):
    def merge(self, big, small):
        assert self.ids[small.id] == 602 and self.ids[big.id] == 380
        self.before = inventory(self)[0]
        g = self.g
        wk = self._forward_nodes(big)
        take = self.owner[wk] == small.id
        k = np.flatnonzero(take)
        j = nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
        ok = small.mask[j]
        k, j = k[ok], j[ok]
        hit = ~big.mask[k] & ~small.cont[j]
        src, dst = j[hit], k[hit]
        read = np.bincount(src, weights=g.area[dst]/1e9, minlength=g.size)
        exposed = self.owner[self._forward_nodes(small)] == small.id
        for hidden in [False, True]:
            for own in [False, True]:
                m = small.mask & ~small.cont & (exposed == own) & ((small.under>0) == hidden)
                for read_any in [True,False]:
                    sel = m & ((read>0)==read_any)
                    volume = ocean(g, small, sel)
                    a = read[sel]
                    gain = np.array([a.sum()*1e3, a@small.thick[sel], a@small.sed[sel]])
                    self.rows.append((f'buried={int(hidden)} own={int(own)} read={int(read_any)}',gain-volume))
                    self.info.append(dict(hidden=hidden, own=own, read=read_any, count=int(sel.sum()),
                                          crust=volume[1], sediment=volume[2], to_crust=gain[1], to_sediment=gain[2]))
        overwrite = k[big.mask[k] & ~big.cont[k] & small.cont[j]]
        self.rows.append(('replace_destination', -ocean(g,big,overwrite)))
        self.big = big
        arrived = big.mask.copy()
        arrived[k] = True
        self.seam = ((self.owner[wk] == big.id) | take) & ~arrived
        super().merge(big,small)
        self.change = inventory(self)[0]-self.before
        np.testing.assert_allclose(sum(v for k,v in self.rows), self.change,atol=.01,rtol=1e-9)

    def _carry_hidden(self,small):
        self.rows.append(('seam',ocean(self.g,self.big,self.seam & ~self.big.cont)))
        before = inventory(self)[0]
        super()._carry_hidden(small)
        self.rows.append(('carry_hidden',inventory(self)[0]-before))


def census():
    sim,h = forced.resume(ROOT,200,CACHE)
    sim.__class__ = Audit
    sim.rows,sim.info,sim.ids = [],[],{p.id:k for k,p in h.items()}
    labels,vectors,_ = forced.load_stage(ROOT/'stages',200,sim.g)
    forced.transfer(sim,h,labels,vectors)
    save(OUT/'ocean-source.csv',sim.info)
    save(OUT/'ocean-weld.csv',[dict(name=k,km2=v[0],km3=v[1],sed_km3=v[2]) for k,v in sim.rows])
    print('Ocean weld km2 km3 sediment_km3',sim.change)
    for name,v in sim.rows:
        print(name,np.round(v,1))


def negative():
    baseline = []
    for mode in (None,'retain'):
        sim,h = forced.resume(ROOT,145,CACHE)
        if mode:
            sim.parent_frame = mode
        for t in [145,144]:
            h,info = forced.drive(sim,h,ROOT/'stages',t)
            code = digest(sim.state())
            if mode:
                assert code==baseline[145-t]
            else:
                baseline.append(code)
    print('Negative control states', baseline)


if __name__=='__main__':
    census()
    negative()
