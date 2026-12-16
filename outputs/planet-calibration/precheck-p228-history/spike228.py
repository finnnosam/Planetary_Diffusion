"""Check the column feeding the continuous run's 82 Ma pre-erosion peak."""
import numpy as np
from verify228 import resume, history, win, forced, ROOT, OUT, ARMS
from scripts.earth_event_atlas import save


class Observe(win.Driven):
    def merge(self,big,small):
        self.pair = (big.id,small.id)
        super().merge(big,small)
        self.observe(f'weld {small.id} into {big.id}')

    def observe(self,event):
        for pl in self.plates:
            if pl.id in self.columns:
                i = self.columns[pl.id]
                self.rows.append(dict(arm=self.arm,age=self.age,event=event,plate=pl.id,local=i,
                              present=bool(pl.mask[i]),thickness=float(pl.thick[i]),sed=float(pl.sed[i])))

    def _rift(self):
        self.pid = self.material_owner[self.node]
        self.local = self._claim_idx[self.owner_slot[self.node],self.node]
        self.start = self.world['thick'][self.node]
        return super()._rift()

    def _erode(self,thick):
        i = self.node
        h = thick[i]
        result = super()._erode(thick)
        self.measures = dict(plate=self.pid,local=self.local,entry_thickness=self.start,
                             before_thickness=h,sed=self.world['sed'][i],slab=self.mantle.flow.h_air[i],
                             pre_erosion=self.z_last[i],erosion=result[0][i])
        return result


def run():
    out,columns = [],[]
    node = history('continuous')[250-82]['before_erosion']['node']
    for arm in ARMS:
        sim,hosts = resume(arm,85)
        sim.__class__ = Observe
        sim.arm,sim.node,sim.rows = arm,node,columns
        sim.columns = {}
        for policy in ARMS:
            with np.load(OUT/policy/'082.npz') as frame:
                pid,j = divmod(int(frame['reader'].cumsum()[node]),sim.g.size)
                sim.columns[pid] = j
        for t in [84,83,82]:
            sim.age = t
            sim.observe('departure')
            hosts,_ = forced.drive(sim,hosts,ROOT/'stages',t+1)
            win.water(sim)
            assert win.digest(sim.state())==history(arm)[250-t]['digest']
            if t==82:
                assert sim.columns[sim.pid]==sim.local
            out.append(dict(arm=arm,age=t,node=node,**sim.measures,committed=sim._surface[1][node]))
            sim.observe('arrival')
    save(OUT/'spike.csv',out)
    save(OUT/'welds.csv',columns)


if __name__=='__main__':
    run()
