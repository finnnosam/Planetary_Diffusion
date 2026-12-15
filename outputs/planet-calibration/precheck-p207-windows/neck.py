"""Track the northern, eastern and southern exits at the 22 Ma closure."""
import argparse
from unittest.mock import patch

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_landscape import graph_landscape as gl
from planet_tectonics import shelf
from scripts.earth_windows import ROOT,OUT,CACHE,forced,reference,digest,water
from scripts.earth_window_read import instrument,Steps,Regions,field_terms,bed_fields
from scripts.earth_event_atlas import save
from erosion import measure

SITES = np.array([162615,162404,164122,168913,169343,182495,182712,187904])


class Recorder:
    def __init__(self,sim,name):
        self.sim,self.name = sim,name
        self.old_surface,self.old_shelf = gl.surface_step,shelf.shelf_step_column
        self.stages = []
        self.serial = -1
        self.flux = np.zeros((len(SITES),2))

    def surface(self,g,z,seed,*args,**kwargs):
        self.serial += 1
        if self.name=='main':
            from scripts.earth_event_atlas import main_water
            seed = seed & main_water(z,g)
        r = self.old_surface(g,z,seed,*args,**kwargs)
        self.flux[:,0] += r['solid'][SITES]
        for k in SITES:
            self.stages.append(dict(age=-int(self.sim.t),arm=self.name,i=self.serial,site=k,z=z[k],
                                    ocean=r['ocean'][k],seed=seed[k],spill=r['zf'][k],rec=r['rec'][k],
                                    catchment=r['area'][k]/1e6,regular=r['solid'][k],shelf=0.,shelf_z=np.nan))
        return r

    def shore(self,g,z,ocean,avail,kappa,hwb,rc,*args,**kwargs):
        if self.name=='no_waves':
            kappa = 0.
        if self.name=='no_cliff':
            rc = 0.
        result = self.old_shelf(g,z,ocean,avail,kappa,hwb,rc,*args,**kwargs)
        self.flux[:,1] += result[-1][SITES]
        for row,k in zip(self.stages[-len(SITES):],SITES,strict=True):
            row.update(shelf=result[-1][k],shelf_z=z[k])
        return result


def intervene(sim,name,t):
    if name=='no_shelf':
        sim.p['shelf_kappa_m2_yr'] = 0.
    if name=='continuous':
        sim.p['mantle_water_rule'] = 'continuous'
    if name=='held' and t==23:
        mantle = sim.mantle
        knots = mantle._knots_at
        fixed = knots(mantle.unplaced,sim.t)
        mantle._knots_at = lambda v,t: fixed if v is mantle.unplaced else knots(v,t)
    if name=='committed':
        sim.z_last = sim._surface[1].copy()


def run(name):
    sim,h = forced.resume(ROOT,23,CACHE)
    g = sim.g
    reg = Regions(g)
    checks = reference()
    assert checks['23']==digest(sim.state())
    rows,stages,gates,regions = [],[],[],[]
    for t in (23,22):
        initial = field_terms(sim,sim.state())
        former = {p.id:p.Q.copy() for p in sim.plates}
        last = sim.z_last.copy()
        record = Recorder(sim,name)
        instrument(sim)
        intervene(sim,name,t)
        with patch.object(gl,'surface_step',record.surface),patch.object(shelf,'shelf_step_column',record.shore):
            h,info = forced.drive(sim,h,ROOT/'stages',t)
        st = sim.state()
        if name=='control':
            assert digest(st)==checks[str(t-1)]
        water(sim)
        d = sim.diagnostic
        np.testing.assert_allclose(g.area@(d['deposit']+d['cut'])/1e9,0.,atol=1.)
        stages += record.stages
        f = bed_fields(sim,st)
        for b in ('Amazon','Parana'):
            q = reg.masks[b]&(reg.paths['key'][23]>=0)
            site = reg.anchors['Amazon_west' if b=='Amazon' else 'Chaco']
            for step,field,sea in [('pre',f['pre'],d['presea']),('post',f['z'],sim.sea_level)]:
                r = measure(g,reg.paths,q,site,t-1,step,field,sea)
                gates.append(dict(arm=name,region=b,**r))
        for r in reg.read(sim,st):
            regions.append(dict(arm=name,**r))
        by_id = {p.id:p for p in sim.plates}
        for j,k in enumerate(SITES):
            pid = sim.owner[k]
            prev = nearest_nodes(g,(g.xyz[[k]]@by_id[pid].Q)@former[pid].T)[0]
            r,s = record.flux[j]
            rows.append(dict(arm=name,age=t-1,site=k,plate=pid,prev=prev,prior_flag=last[k]<0,
                             prior_wet=initial['z'][k]<0,presea=d['presea'],sea=sim.sea_level,
                             **{key:v[k] for key,v in f.items()},
                             **{'prior_'+key:v[prev] for key,v in initial.items()},
                             regular=r,shelf=s,deep=d['deposit'][k]+d['cut'][k]-r-s))
    return rows,stages,gates,regions


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--arms',nargs='+',default=['control','no_shelf','no_waves','no_cliff','committed','continuous','held','main'])
    p.add_argument('--output',default='neck')
    args = p.parse_args()
    out = OUT/args.output
    out.mkdir(exist_ok=False)
    results = [[],[],[],[]]
    for arm in args.arms:
        readings = run(arm)
        for target,z in zip(results,readings,strict=True):
            target.extend(z)
        for f,r in zip(('sites','stages','gates','regions'),results,strict=True):
            save(out/f'{f}.csv',r)
        print(arm,*[(r['age'],round(r['sill'],1),round(r['main'],2)) for r in readings[2] if
                     r['label']=='post' and r['region']=='Amazon'],flush=True)
