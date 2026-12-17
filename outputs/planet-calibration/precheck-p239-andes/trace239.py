"""Observe the same two coupled prescribed replays used in pass 238."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p238-footprint'))
from run238 import OUT as LAST, prior, BASE, ROOT, forced, win, mf, OUTPUTS
from pairs238 import CONTACT, records, CubeSphere, save
from planet_tectonics import slab_supply as ss

OUT = OUTPUTS/'earth-andes-239'
ARMS = {'direction':CONTACT/'late','footprint':LAST/'footprint-unique-42'}
IDS = (5,59)
DEPOSIT = mf.SlabRecord.deposit


class Trace:
    def __init__(self,s,arm):
        self.s = s
        self.path = ARMS[arm]
        self.folder = OUT/arm
        self.folder.mkdir(parents=True,exist_ok=True)

    def move(self,a,i,b,j):
        self.moves.append(np.column_stack((np.full(i.size,a.id),i,np.full(i.size,b.id),j)))

    def holes(self,mask,nbr):
        h,src = prior.HOLES(mask,nbr)
        v = sys._getframe(1).f_locals
        p = v['pl']
        if p.id in IDS:
            i = np.flatnonzero(v['new'])
            w = v['wn'][i]
            a = np.flatnonzero(h)
            self.data[f'fill{p.id}'] = np.column_stack((i,self.s.new_crust[w],v['idx'][v['k'],w],w))
            self.data[f'hole{p.id}'] = np.column_stack((a,src[a]))
        return h,src

    def watch(self,record,*args):
        v = sys._getframe(2).f_locals
        gone = v['gone']
        with np.load(self.path/f'loss-{self.age:03}.npz') as f:
            for k in ('down','over','node','site','born','accepted'):
                a = f['removed_'+('match' if k=='accepted' else k)]
                np.testing.assert_array_equal(a,v[k][gone])
            np.testing.assert_allclose(f['mass'],args[2][args[2]>0],rtol=1.e-12)
        j = np.isin(v['down'],IDS)
        for k in ('down','over','node','site','previous','born','fresh','gone','cell','entry','source','area'):
            self.data[k] = v[k][j]
        return DEPOSIT(record,*args)

    def frame(self):
        s,d = self.s,self.data
        d['moves'] = np.vstack(self.moves+[np.empty((0,4),int)])
        for p in s.plates:
            if p.id not in IDS:
                continue
            idx = np.flatnonzero(p.mask)
            d[f'live{p.id}'] = np.column_stack((idx,p.born[idx],p.under[idx],p.cont[idx]))
            d[f'Q{p.id}'] = p.Q
        if self.age<42:
            d['aliases'] = np.array(list(s._front_aliases.items()),int).reshape(-1,2)
            for k,a in zip(('cells','donor','host','rate','normal'),s._slab_front,strict=True):
                d[k] = a
            for k in ('owner','material_owner','btype','b_other','trench','conv_rate','new_crust'):
                d[k] = getattr(s,k)
            d['cont'] = s.world['cont']
        np.savez_compressed(self.folder/f'{self.age}.npz',**d)

    def reset(self,t):
        self.age,self.moves,self.data = t,[],{}


def run(arm,end=0):
    with patch.object(forced,'_restore_driver',prior.initializer):
        s,hosts = forced.resume(ROOT,42,BASE)
    if arm=='footprint':
        s.p['claim_rule'] = 'footprint'
    assert s.crossing_rule=='material' and not getattr(s,'_on_host_move',None)
    c = prior.Contact(s,'unique')
    r = Trace(s,arm)
    r.reset(42)
    r.frame()
    s._on_host_move = r.move
    print(arm,s.p['hidden_steps'],flush=True)
    with patch.multiple(forced,load_stage=c.stage,transfer=c.transfer), \
         patch.object(s,'_ocean_polarity',c.ocean), patch.object(s,'_pair_polarity',c.boundary), \
         patch.object(prior.composition,'plate_holes',r.holes), patch.object(mf.SlabRecord,'deposit',lambda obj,*x: r.watch(obj,*x)):
        for t in range(41,end-1,-1):
            r.reset(t)
            hosts,stats = forced.drive(s,hosts,ROOT/'stages',t+1)
            r.frame()
            if t%4==0 or t==41:
                print(arm,t,len(r.data['site']),flush=True)


if __name__=='__main__':
    run(sys.argv[1])
