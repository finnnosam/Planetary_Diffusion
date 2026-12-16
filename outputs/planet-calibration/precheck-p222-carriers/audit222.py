"""Observe transfers and new addresses without changing the pass 221 driver."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p221-divergence'))
import branch
from locations import OUT as OLD, OUTPUTS, ROOT, CACHE, sample, save, load, distance, grid
from collect import forced, win, RUN
from planet_tectonics import composition
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere

OUT = OUTPUTS/'earth-carriers-222'


def replay(start,mode):
    folder = OUT/str(start)
    info = folder/(mode+'-audit')
    info.mkdir(exist_ok=True,parents=True)
    transfer,move,holes = forced.transfer,forced.change_host,composition.plate_holes
    active = {}
    gap_links = []
    attempts = []

    def assign(sim,hosts,labels,vectors):
        attempts.clear()
        gap_links.clear()
        active.clear()
        active.update(sim=sim,labels=labels)
        # drive has restored material ownership before calling transfer.
        result,stats = transfer(sim,hosts,labels,vectors)
        lookup = {p.id:k for k,p in result.items()}
        lookup.update(sim.remnants)
        active['lookup'] = lookup
        return result,stats

    def change(g,src,dst,donors,target,dst_world,**kwargs):
        sim = active['sim']
        w = sim._forward_nodes(src)[donors]
        assert (sim.owner[w]==src.id).all() and (src.under[donors]==0).all()
        x = g.xyz[donors]@src.Q.T@dst.Q
        near = nearest_nodes(g,x)
        choices = np.column_stack((near,g.nbr[near]))
        inside = (choices>=0)&(target[dst_world[choices]]==dst.id)
        open_count = np.sum(inside&~dst.mask[choices],axis=1)
        value = move(g,src,dst,donors,target,dst_world,**kwargs)
        # 1 outside the destination, 2 full, 3 contention, 4 moved.
        code = np.where(~src.mask[donors],4,np.where(open_count,3,np.where(inside.any(1),2,1)))
        attempts.append(np.stack([src.id*g.size+donors,code]))
        return value

    def fill(mask,nbr):
        hole,src = holes(mask,nbr)
        if hole.any():
            p, = [p for p in active['sim'].plates if p.mask is mask]
            gap_links.append(p.id*mask.size+np.stack([np.flatnonzero(hole),src[hole]]))
        return hole,src

    class Observe(branch.Record):
        def _backarc_strips(self):
            for i,f,_ in getattr(self,'backarc_steps',[]):
                k = self.owner_slot[i]
                p = self.plates[k]
                j = self._claim_idx[k,f]
                self.backarc_keys.append((p.id*self.g.size+j, int(p.mask[j]), int(p.cont[j])))
            super()._backarc_strips()

        def step(self):
            g = self.g
            pre = []
            for p in sorted(self.plates,key=lambda p:p.id):
                j = np.flatnonzero(p.mask)
                w = self._forward_nodes(p)[j]
                pre.append((p.id,active['lookup'][p.id],self.owner[w]==p.id,p.under[j]>0,
                            active['labels'][w],p.cont[j]))
            self.backarc_keys = []
            super().step()
            arc = np.array(self.backarc_keys,dtype='i4').reshape(-1,3)
            t = round(-self.t)
            if t>=150:
                return
            live = win.keys(self)
            new = np.setdiff1d(live,self.entered,assume_unique=True)
            links = np.concatenate(gap_links+[np.empty((2,0),int)],axis=1)
            gap = new[~np.isin(new,links[0]) & ~np.isin(new,arc[:,0])]
            # Verify the remaining new addresses against their actual world gaps.
            land = np.zeros(len(gap),bool)
            opened = np.zeros(len(gap),bool)
            for p in self.plates:
                match = gap//g.size==p.id
                if match.any():
                    w = self._forward_nodes(p)[gap[match]%g.size]
                    opened[match] = self.new_crust[w]
                    assert (self.new_crust[w] | ~self.world['cont'][w]).all()
                    land[match] = p.cont[gap[match]%g.size]
            attempt = np.concatenate(attempts+[np.empty((2,0),int)],axis=1)
            extra = dict(arc=arc,opened=opened)
            if t%5==0:
                extra['z'] = self._surface[1].copy()
            if t==0:
                extra['new_world'] = np.packbits(self.new_crust)
            ids,hosts,owner,buried,labels,cont = zip(*pre)
            np.savez_compressed(info/f'{t:03}.npz',ids=ids,hosts=hosts,owner=np.packbits(np.concatenate(owner)),
                                buried=np.packbits(np.concatenate(buried)),labels=np.concatenate(labels).astype('i4'),
                                cont=np.packbits(np.concatenate(cont)),hole=links.astype('i4'),
                                gap=gap.astype('i4'),land=land,attempt=attempt.astype('i4'),**extra)

    with patch.object(forced,'transfer',assign),patch.object(forced,'change_host',change),\
         patch.object(composition,'plate_holes',fill),patch.object(branch,'Record',Observe),\
         patch.object(branch,'START',start),patch.object(branch,'OUT',folder):
        if start!=200:
            branch.run(mode)
            return
        # Earliest inherited links come from the verified pass 215 control.
        assert mode=='control'
        sim,hosts = forced.resume(ROOT,start,RUN)
        sim.__class__ = Observe
        expected = {r['age']:r['hash'] for r in json.loads((ROOT/RUN/'response.json').read_text())}
        assert win.digest(sim.state())==expected[start]
        for age in range(start-1,84,-1):
            sim.blocks,sim.moves,sim.weld = [],[],[]
            hosts,_ = win.advance(sim,hosts,None,age+1,ROOT)
            assert win.digest(sim.state())==expected[age]
            win.water(sim)
            if age%10==0:
                print('Earlier control',age,flush=True)


if __name__=='__main__':
    assert sys.argv[2] in ('control','persist')
    replay(int(sys.argv[1]),sys.argv[2])
