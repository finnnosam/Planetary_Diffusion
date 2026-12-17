"""Prescribed local oceanic contacts. All experiments are confined to this replay."""
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p234-burial'))
import trace234 as replay
from trace234 import win, forced, OUTPUTS, BASE, save, ROOT, initializer, mf, diagnostics, OUT as OLD
from compare234 import E3, coords, box
from planet_grid.fields import nearest_nodes
from planet_tectonics.params import SUBDUCTION

OUT = OUTPUTS/'earth-contact-235'
ARMS = ('local','hold','both','unique','overlap')
STAGE,CHANGE,TRANSFER = forced.load_stage,forced.change_host,forced.transfer
OCEAN,PAIR = win.Driven._ocean_polarity,win.Driven._pair_polarity


class Contact:
    def __init__(self,sim,arm):
        self.sim = sim
        self.arm = arm
        self.g = sim.g
        self.h = np.sqrt(self.g.area.mean())
        with np.load(E3/'trenches.npz') as f:
            self.T = dict(f)

    def stage(self,folder,age,g,**kwargs):
        labels,vectors,stats = STAGE(folder,age,g,**kwargs)
        self.labels = labels
        d = self.T
        j = (d['t']==age)&(d['conv_mm_yr']>0)
        xyz,n = d['xyz'][j],d['n_over'][j]
        a = self.h*2/g.radius
        def sample(sign):
            return labels[nearest_nodes(g,np.cos(a)*xyz+sign*np.sin(a)*n)]
        down,over = sample(-1),sample(1)
        s,o = d['sub_pid'][j],d['over_pid'][j]
        ok = (down!=over)&((s==down)|(o==over))&(s!=over)&(o!=down)
        self.xyz = xyz[ok]
        self.down,self.over = down[ok],over[ok]
        pairs = set(zip(self.down.tolist(),self.over.tolist()))
        self.one_way = {(s,o) for s,o in pairs if (o,s) not in pairs}
        self.reach = self.h+np.maximum(self.h,d['conv_mm_yr'][j][ok]*1000)
        self.count = dict(age=age-1,arcs=int(j.sum()),resolved=int(ok.sum()),held=0,flips=0,front=0)
        return labels,vectors,stats

    def assign(self,hosts):
        self.mapping = {pl.id:k for k,pl in hosts.items()}
        self.mapping.update(getattr(self.sim,'remnants',{}))
        self.lookup = np.full(max(self.mapping)+1,-1,dtype=int)
        for i,k in self.mapping.items():
            self.lookup[i] = k

    def transfer(self,sim,hosts,labels,vectors):
        self.assign(hosts)
        new,stats = TRANSFER(sim,hosts,labels,vectors)
        self.assign(new)
        return new,stats

    def match(self,nodes,left,right,*,extend=False):
        """Sign is +1 where left descends, -1 where right descends, 0 unresolved."""
        result = np.zeros(len(nodes),np.int8)
        if not len(nodes) or not len(self.xyz):
            return result
        for lo in range(0,len(nodes),512):
            part = slice(lo,lo+512)
            cos = self.g.xyz[nodes[part]]@self.xyz.T
            ref = np.argmax(cos,axis=1)
            angle = np.arccos(np.clip(cos[np.arange(len(ref)),ref],-1,1))
            near = angle*self.g.radius<=self.reach[ref]
            a,b = left[part],right[part]
            u,v = self.down[ref],self.over[ref]
            result[part] = np.where(near,np.select([(a==u)&(b==v),(a==v)&(b==u)],[1,-1]),0)
        if extend:
            for j,(a,b) in enumerate(zip(left,right)):
                if (a,b) in self.one_way:
                    result[j] = 1
                elif (b,a) in self.one_way:
                    result[j] = -1
        return result

    def change(self,g,src,dst,donors,*args,**kwargs):
        if len(donors) and src.id in self.mapping:
            nodes = self.sim._forward_nodes(src)[donors]
            sign = self.match(nodes,np.full(len(nodes),self.mapping[src.id]),self.labels[nodes])
            hold = (sign==1)&~src.cont[donors]
            self.count['held'] += int(hold.sum())
            donors = donors[~hold]
        return CHANGE(g,src,dst,donors,*args,**kwargs)

    def ocean(self,claimed,cont_k,age_k,nclaim,top):
        sim = self.sim
        out = OCEAN(sim,claimed,cont_k,age_k,nclaim,top)
        # Only simple two-grid overlaps. Never displace a continental column.
        i = np.flatnonzero((nclaim==2)&~(claimed&cont_k).any(0))
        if len(i):
            a,b = np.nonzero(claimed[:,i].T)[1].reshape(-1,2).T
            ids = self.lookup[[p.id for p in sim.plates]]
            sign = self.match(i,ids[a],ids[b],extend=self.arm in ('unique','overlap'))
            win = np.select([sign==1,sign==-1],[b,a],default=out[i])
            self.count['flips'] = int(np.sum(out[i]!=win))
            out[i] = win
        return out

    def boundary(self,bt,trench):
        sim = self.sim
        out = PAIR(sim,bt,trench)
        own,cont = sim.owner,sim.world['cont']
        i = np.flatnonzero((bt==SUBDUCTION)&~cont)
        nb = self.g.nbr[i]
        ocean = (nb>=0)&(own[nb]!=own[i,None])&~cont[nb]
        j = nb[np.arange(len(i)),np.argmax(ocean,axis=1)]
        both = ocean.any(1)
        i,j = i[both],j[both]
        sign = self.match(i,self.lookup[own[i]],self.lookup[own[j]],extend=self.arm=='unique')
        use = sign!=0
        self.count['front'] = int(np.sum(out[i[use]]!=(sign[use]==1)))
        out[i[use]] = sign[use]==1
        return out


def run(arm,start=100):
    assert arm in ARMS
    assert start in (100,42)
    folder = OUT/(arm if start==100 else 'late')
    folder.mkdir(exist_ok=True,parents=True)
    with patch.object(forced,'_restore_driver',initializer):
        sim,hosts = forced.resume(ROOT,start,OLD if start==100 else BASE)
    contact = Contact(sim,arm)
    h = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    assert win.digest(sim.state())==h[start]['digest']
    with (folder/f'replay-{start}.jsonl').open('w') as log, patch.object(replay,'OUT',folder), \
         patch.object(mf.SlabRecord,'deposit',replay.watch), \
         patch.multiple(forced,load_stage=contact.stage,transfer=contact.transfer,
                        change_host=contact.change if arm in ('hold','both') else CHANGE), \
         patch.object(sim,'_ocean_polarity',contact.ocean if arm!='hold' else sim._ocean_polarity), \
         patch.object(sim,'_pair_polarity',contact.boundary if arm!='hold' else sim._pair_polarity):
        for age in range(start-1,69 if start==100 else -1,-1):
            hosts,stats = forced.drive(sim,hosts,ROOT/'stages',age+1)
            info = dict(**contact.count,ids=contact.mapping,supply=sim.slab_supply,water=win.water(sim),
                        sea=float(sim.sea_level),peak=float(sim._surface[1].max()),**diagnostics(sim))
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            if age%5==0 or age==99:
                np.savez_compressed(folder/f'surface-{age}.npz',raw=sim._surface[1],H=sim.mantle.flow.H)
                print(arm,age,contact.count,flush=True)
            if age==0:
                f = sim.mantle.flow
                loads = f.record.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
                np.testing.assert_allclose(f.kernels.surface(loads)[0]/f.rho_m,f.H,atol=1.e-7)
                np.savez_compressed(folder/'loads.npz',radii=f.radii,loads=loads)


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 100)
