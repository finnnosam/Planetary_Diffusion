"""Trace real basin deficits, the initial lowlands and the dry-space column budget."""
import argparse
import copy
import json
import numpy as np

from planet_grid.fields import nearest_nodes
from scripts.earth_event_atlas import low, save
from scripts.earth_event_paths import previous,find
from scripts.earth_window_read import Regions
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import metrics,local_metrics,dry_budget,surface_cases
from scripts.earth_windows import CACHE,OUT,ROOT,reference,digest,forced,AGES
from scripts.plate_origins import FIELDS

DATES = (250,240,225,210,200,199,190,165,150,145,130,123,115,90,70,51,40,30,25,20,10,0)


class Early:
    """Follow low initial continental columns independently of their final height."""
    def __init__(self,s):
        g = s.g
        active = low(s._surface[1]) & s.world['cont']
        i = np.flatnonzero(active)
        self.key = np.full(len(i), -1, dtype=np.int64)
        for plate in s.plates:
            part = s.owner[i] == plate.id
            j = nearest_nodes(g, g.xyz[i[part]]@plate.Q)
            assert plate.mask[j].all()
            self.key[part] = plate.id*g.size+j
        assert (self.key >= 0).all()
        self.initial = s._surface[1][i]
        self.area = g.area[i]/1.e12
        self.moved = np.zeros(len(i),bool)
        self.rows = []

    def read(self,s,b):
        t = int(-s.t)
        g = s.g
        # A weld cannot have a unique inverse. Stop the path at that loss.
        with np.load(CACHE/f'address-{t:03}.npz') as d:
            if t < 250:
                new = previous(self.key,d['moves'][::-1])
                self.moved |= new != self.key
                self.key = new
                self.key[~find(np.cumsum(d['entered']),self.key)[1]] = -1
            self.key[~find(np.cumsum(d['live']),self.key)[1]] = -1
            if t not in DATES:
                return
            alive = self.key >= 0
            k = self.key[alive]
            idx = np.searchsorted(d['ids'],k//g.size)
            assert np.array_equal(d['ids'][idx],k//g.size)
            v = np.einsum('ijk,ik->ij',d['Q'][idx],g.xyz[k%g.size])
            w = nearest_nodes(g,v)
            unburied = ~np.isin(k,d['buried']) & (s.owner[w] == k//g.size)
        groups = dict(live=alive[alive], exposed=unburied, stable=unburied & ~self.moved[alive])
        for name,m in groups.items():
            a = self.area[alive][m]
            fields = {key:np.average(x[w[m]],weights=a) for key,x in b.items() if key!='z'}
            row = metrics(b['z'][w[m]],a,self.initial[alive][m])
            self.rows.append(dict(age=t,group=name,**row,**fields))


class Floor:
    def __init__(self,name,start,end):
        self.name,self.start,self.end = name,start,end
        self.reg = self.early = None
        self.actual,self.cases = [],[]
        if name=='parent':
            self.record = [json.loads(s) for s in (ROOT/'keep-parent-207/history.jsonl').read_text().splitlines()]
            self.confirmed = {}

    def __call__(self,sim,h,st,result,out):
        t = int(-sim.t)
        if self.name=='parent':
            self.confirmed[t] = digest(st)
            for key,value in result.items():
                if key not in ('water','sea'):
                    assert value==self.record[250-t][key],(t,key)
            assert float(st['sea_level_m'])==self.record[250-t]['sea']
            if t in AGES:
                with np.load(ROOT/f'keep-parent-207/{t:03}.npz') as d:
                    for key in FIELDS:
                        np.testing.assert_array_equal(d[key],st[key])
            if t in (142,101,17):
                branch = copy.copy(sim)
                for key in ('diagnostic','moves'):
                    vars(branch).pop(key,None)
                forced.save_checkpoint(ROOT,out,branch,h)
            if t==self.end:
                (out/'hashes.json').write_text(json.dumps(self.confirmed))
        if self.reg is None:
            self.reg = Regions(sim.g)
            if self.name == 'control' and self.start == 250:
                self.early = Early(sim)
        reg = self.reg
        b = dry_budget(sim,st)
        if self.early is not None:
            self.early.read(sim,b)
        w = reg.paths['world'][t]
        f = {k:x[w] for k,x in b.items()}
        p = sim.p
        d = getattr(sim,'diagnostic',None)
        for key in ('pre','cut','deposit','gather','initial_sed','flow','rift','stack'):
            f[key] = d[key][w] if d else np.full(len(w),np.nan)
        f['lith_age'] = (sim.t-sim.world['therm'])[w]
        f['orogen_age'] = (sim.t-sim.world['orog'])[w]
        f['rock'] = sim.world['rock'][w]
        for fixed in (False,True):
            for name,use,row in local_metrics(reg,t,f['z'],fixed=fixed):
                a = reg.a[use]/row['area']
                terms = {k:a@v[use] for k,v in f.items() if k!='z'}
                self.actual.append(dict(age=t,region=name,fixed=int(fixed),sea=sim.sea_level,**row,**terms))
        if t in DATES or t in (self.end,self.start):
            for mode,z,sea in surface_cases(sim,b):
                f['read_'+mode] = z[w]
                for name,_,row in local_metrics(reg,t,z[w],patch=True):
                    self.cases.append(dict(age=t,region=name,mode=mode,sea=sea,**row))
            np.savez_compressed(out/f'floor-{t:03}.npz',sea=sim.sea_level,
                                **{k:y.astype('f4') for k,y in f.items()})
        if t == self.end:
            if self.early is not None:
                save(out/'initial_low.csv',self.early.rows)
            save(out/'depth.csv',self.actual)
            save(out/'reads.csv',self.cases)


def run(name,start,end):
    def init(s,h,out):
        if name=='parent':
            s.parent_frame='retain'
    simulate(f'floor-{name}-{start}',start,end,initialise=init,after=Floor(name,start,end),
             stride=5,expect=reference() if name=='control' else None,
             gates=False,collect_maps=True,keep=DATES)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['control','parent'])
    p.add_argument('--start',type=int,default=250)
    p.add_argument('--end',type=int,default=0)
    a = p.parse_args()
    run(a.mode,a.start,a.end)
