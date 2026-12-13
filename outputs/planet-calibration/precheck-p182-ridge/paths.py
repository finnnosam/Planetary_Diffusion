"""Track host changes without changing any simulation array. Check paired endpoints."""
import sys
from collections import defaultdict
import numpy as np
from scripts import earth_forced
from ridge import START, OUT, CubeSphere, replay
from delivery import Delivery
from measure import delivered, footprint


class Follow(Delivery):
    def __init__(self,*args):
        super().__init__(*args)
        self.origin = defaultdict(lambda:np.full(self.sim.g.size,-1,dtype=int))
        for k,kind in self.status.items():
            self.origin[k] = np.where(kind,np.arange(self.sim.g.size),-1)
        self.hops = defaultdict(lambda:np.zeros(self.sim.g.size,np.int32))
        change = earth_forced.change_host

        def record(frame,what,value):
            if what=='return' and frame.f_code is change.__code__ and value:
                state = frame.f_locals
                a,b = state['src'].id,state['dst'].id
                i,j = state['old'],state['new']
                assert len(i)==len(j) and len(set(j))==len(j)
                assert np.isclose(self.sim.g.area[i].sum(),value)
                self.origin[b][j] = self.origin[a][i]
                self.hops[b][j] = self.hops[a][i]+1
                self.origin[a][i] = -1

        def track(*args):
            previous = sys.getprofile()
            sys.setprofile(record)
            try:
                return change(*args)
            finally:
                sys.setprofile(previous)
        earth_forced.change_host = track

    def retain(self):
        for p in self.sim.plates:
            self.origin[p.id][~(p.mask & p.cont)] = -1

    def site(self,pid,index):
        return self.origin[pid][index],self.hops[pid][index]

    def collect(self,incoming,frame):
        delivered = super().collect(incoming,frame)
        for p,consumed in zip(self.sim.plates,frame['consumed'],strict=True):
            self.origin[p.id][consumed] = -1
        return delivered


def report():
    g = CubeSphere(217)
    near = footprint(g)[1]
    before = delivered('forward',near)
    after = delivered('transfers',near)
    np.testing.assert_array_equal(before[:,[0,1,4,7,8]],after[:,[0,1,4,7,8]])
    with np.load(OUT/'age_check.npz') as f:
        added,plate,ages = f['added'],f['plate'],f['a']
    v = before[:,-1]
    source = after[:,5].astype(int)
    target = (before[:,2]==505)&(before[:,3]==2)
    known = (source>=0)&added[source]
    indirect = (after[:,6]>0)&known
    print('total to 505, from added through transfers, unknown',v[target].sum(),
          v[target & indirect].sum(),v[target & (source<0)].sum())
    start = np.where(source<0,-1,plate[source])
    rows = np.column_stack((before[:,2],before[:,5],start,known,after[:,6]))
    for row in np.unique(rows,axis=0):
        select = (rows==row).all(1)
        volume = v[select].sum()
        if volume>1:
            print('receiver, donor, initial plate, added, transfers',row,'km3',volume)
    assert (~np.isfinite(ages[source])|known|(source<0)).all()
    assert (OUT/'transfers/run.jsonl').read_bytes()==(OUT/'forward/run.jsonl').read_bytes()


if __name__ == '__main__':
    folder = OUT/'transfers'
    folder.mkdir()
    replay('forward',folder,dict(np.load(START/'control/initial.npz')),Follow)
    report()
