"""Reconstruct exactly where the sampled solid sediment changed, before and after the surface solve."""
import argparse
from contextlib import ExitStack
import json
from unittest.mock import patch
import numpy as np

from planet_landscape import graph_landscape as gl
from planet_tectonics import shelf
from scripts.earth_event_atlas import save
from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_window_branch import departure
from scripts.earth_windows import OUT,advance,forced,digest,reference,water


class Capture:
    """Intercept the original kernel calls, passing their numerical results straight through."""
    def __init__(self,s):
        self.s=s
        self.orig=gl.surface_step
        self.land=gl.erode_and_deposit_column
        self.ocean=gl.marine_sediment_kept
        self.deep=gl.fill_and_spill
        self.wave=shelf.shelf_step_column
        self.rows=[]

    def fluvial(self,*args):
        z,zf,ocean,recipient,_,_,area=args[:7]
        lake=(zf-z)>args[13]
        self.factor=args[20]
        v=self.land(*args)
        after,erode,deposit,flux,solid=v
        np.testing.assert_allclose(solid[ocean],0.,atol=1.e-7)
        self.r.update(fluvial=np.minimum(solid,0.),river=np.where(lake,0.,np.maximum(solid,0.)),
                 lake=np.where(lake,np.maximum(solid,0.),0.),input=flux/self.s.g.area,
                 wet=ocean,still=lake,runoff=area/1e6,mouth=flux>0.)
        self.fluvial_net=solid.copy()
        return v

    def marine(self,*args,**kw):
        z,ocean,flux,_,_,a=args[:6]
        dep,lost=self.ocean(*args,**kw)
        incoming=flux>0.
        solid=dep/self.factor
        self.marine_net=solid
        self.r.update(delta=solid*incoming,shelf=solid*(~incoming),
                    unused=lost/self.s.g.area,at_ceiling=incoming&(abs(z+dep-2.)<1.e-6))
        np.testing.assert_allclose(dep@a+lost.sum(),flux.sum(),rtol=1.e-9,atol=1.)
        return dep,lost

    def turbid(self,*args,**kw):
        z,flux,_,a=args[:4]
        result=self.deep(*args,**kw)
        after=result[0] if isinstance(result,tuple) else result
        self.r['deep']=(after-z)*a/self.s.g.area
        np.testing.assert_allclose(self.r['deep']@self.s.g.area,flux.sum(),rtol=1.e-8,atol=1.)
        return result

    def waves(self,*args,**kw):
        result=self.wave(*args,**kw)
        self.r.update(before_wave=args[1].copy(),wave=result[-1].copy())
        return result

    def surface(self,g,z,*args,**kw):
        self.r=dict(z=z.copy(),deep=np.zeros_like(z))
        result=self.orig(g,z,*args,**kw)
        self.r['diffuse']=result['solid']-self.fluvial_net-self.marine_net
        self.rows.append(self.r)
        return result

    def intercept(self):
        stack=ExitStack()
        for obj,fn,replacement in [(gl,'surface_step',self.surface),
            (gl,'erode_and_deposit_column',self.fluvial),(gl,'marine_sediment_kept',self.marine),
            (gl,'fill_and_spill',self.turbid),(shelf,'shelf_step_column',self.waves)]:
            stack.enter_context(patch.object(obj,fn,replacement))
        return stack


FLOWS=('fluvial','river','lake','delta','shelf','diffuse','deep','wave')


def samples(reg,last):
    live=reg.paths['key'][51]>=0
    with np.load(OUT/f'work-51/work-{last:03}.npz') as d:
        lost=(d['instant']>0)&(d['later']<=0)
        same=(d['z0']<=0)&(d['later']<=0)
        exposed=(d['z0']<=0)&(d['later']>0)
    for name,mask in reg.masks.items():
        for kind,select in [('all',live),('sank',lost),('remain',same),('emerged',exposed)]:
            use=mask&live&select
            if use.any():
                yield name,kind,use


def observe(s,t,reg,sets,last,rec,rows,steps):
    w=reg.paths['world'][t]
    g=s.g
    d=s.diagnostic
    after=s._surface[1]
    terms={key:sum(x[key] for x in rec.rows) for key in (*FLOWS,'input','unused')}
    difference=sum(terms[k] for k in FLOWS)-d['deposit']-d['cut']
    assert np.max(abs(difference[d['initial_cont']]))<1.e-5
    h=d['pre']+s.erode_dz
    read=d['initial_sed'][w]-last
    deflection=after+s.sea_level-h-d['presea']
    post=s.world['sed'][w]
    residual=post-last-read-sum(terms[k][w] for k in FLOWS)+d['cut'][w]
    change=dict(previous=last,read=read,solid=post,residual=residual,
          dz=after[w]-d['pre'][w],pre=d['pre'][w],eroded=h[w],post=after[w],change=s.erode_dz[w],
          pressure=deflection[w],cut=d['cut'][w],deposited=d['deposit'][w],
          **{k:x[w] for k,x in terms.items()})
    masks=dict(post_wet=after<=0.,pre_wet=d['pre']<=0.,end_wet=h<=0.,
               dry_after_cut=(h>0)&(after<=0),crossed=(d['pre']>0)&(h<=0.),
               continental=s.world['cont'],was_continental=d['initial_cont'])
    for name,kind,use in sets:
        a=reg.a[use]
        scale=a/a.sum()
        key=dict(age=t,region=name,cohort=kind,area=a.sum())
        sums={k:scale@x[use] for k,x in change.items()}
        signs={k:a@x[w[use]] for k,x in masks.items()}
        rows.append(dict(**key,sea=s.sea_level,before=d['presea'],**sums,**signs))
        if name not in ('Australia','Amazon','Parana','Europe'):
            continue
        for i,sub in enumerate(rec.rows):
            q={k:scale@x[w[use]] for k,x in sub.items()}
            steps.append(dict(**key,step=i+1,**q))
    return post


def run(mode,end):
    s,hosts,_=departure(51)
    assert s.p['marine_diffusion']=='none' and s.p['kernel_units']=='column'
    reg=Regions(s.g)
    out=OUT/f'sediment-{mode}-{end}'
    out.mkdir(exist_ok=True)
    check=OUT/f'water-51-{mode}'
    ref=reference()
    logs=[json.loads(v) for v in (check/'log.jsonl').read_text().splitlines()]
    sets=list(samples(reg,end))
    previous=s.world['sed'][reg.paths['world'][51]]
    rows,steps=[],[]
    if mode=='continuous':
        s.p['mantle_water_rule']=mode
    for age in range(51,end,-1):
        t=age-1
        instrument(s,Steps)
        rec=Capture(s)
        with rec.intercept():
            hosts,info=advance(s,hosts,None,age)
        st=s.state()
        if mode=='control':
            assert digest(st)==ref[str(t)]
        assert dict(**forced.monitor(s,st),sea=s.sea_level,water=water(s),**info,
                    **forced.erosion_peak(s,st))==logs[51-t]
        if (check/f'{t:03}.npz').exists():
            with np.load(check/f'{t:03}.npz') as data:
                for k in ('elevation_m','continental'):
                    np.testing.assert_array_equal(st[k],data[k])
        previous=observe(s,t,reg,sets,previous,rec,rows,steps)
        if t==end or t%5==0:
            print(mode,t,'verified',flush=True)
            save(out/'columns.csv',rows)
            save(out/'substeps.csv',steps)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('end',type=int)
    p.add_argument('modes',choices=['control','continuous'],nargs='+')
    a=p.parse_args()
    for mode in a.modes:
        run(mode,a.end)
