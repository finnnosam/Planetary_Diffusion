"""Self-consistent versus lagged sea loading, at pre-cut, intermediate and commit stages."""
import argparse
import copy
import numpy as np

from scripts.earth_window_read import instrument
from scripts.earth_event_replay import OUT as LEGACY,ROOT as OLD
from scripts.earth_windows import ROOT,OUT,CACHE,forced,reference,digest,water
from scripts.earth_event_atlas import save
from erosion import mask,pool,measure,Refresh


def match(sim,thick,sed):
    """Find a fixed point of the loading level with a secant step and verify it."""
    prior = None
    for count in range(10):
        sea = sim.sea_level
        z,b,h = sim.surface(thick,sed)
        gap = h-sea
        if abs(gap)<1.e-4:
            return z,b,h,sea,count+1
        if prior is not None and prior[1]!=gap:
            proposal = sea-gap*(sea-prior[0])/(gap-prior[1])
            sim.sea_level = proposal if abs(proposal-sea)<2.*abs(gap) else h
        else:
            sim.sea_level = h
        prior = sea,gap
    raise ValueError('Loading residual over tolerance')


class Consistent(Refresh):
    def _elevation_with_sediment(self,thick=None,sed=None):
        # For these runs basin conversion is off. Exactly two calls per step.
        moment = 'pre' if thick is not None else 'post'
        if self.method=='through' and moment=='post':
            self.sea_level = self.level
        s = self.sea_level
        if self.method in ('both','each',moment):
            z,b,h,load,n = match(self,thick,sed)
            self.sea_level = h
        else:
            z,b = super()._elevation_with_sediment(thick,sed)
            load,h,n = s,self.sea_level,1
        if moment=='post':
            self.loading_sea_level = load
        self.diagnostic.update({moment+'_input':s,moment+'_load':load,
                                moment+'_level':h,moment+'_count':n})
        return z,b

    def _erosion_substep(self,i,thick,y,base,z):
        if self.method not in ('each','through') or i==0:
            self.level = self.sea_level
            return
        frozen = copy.copy(self)
        frozen.sea_level = self.level
        th = thick+np.minimum(y,0.)
        sed = np.maximum(y,0.)
        if self.method=='each':
            e,sh,self.level,load,n = match(frozen,th,sed)
        else:
            e,sh,self.level = frozen.surface(th,sed)
        return e-np.where(y>0,sh,y)


def event(history,t,options,tag):
    old = history==198
    root,cache,paths = (OLD,LEGACY/'51',LEGACY) if old else (ROOT,CACHE,OUT)
    folder = OUT/f'load-{history}-{t}{tag}'
    folder.mkdir(exist_ok=False)
    with np.load(paths/'paths.npz') as data:
        p = {k:data[k] for k in ('world','modern','key')}
    checks = {}
    forced.verify(root,'forced',t,t-1,observe=lambda s,h,st:checks.update({int(-s.t):digest(st)}),restart_folder=cache)
    if not old:
        assert checks[t-1]==reference()[str(t-1)]
    rows = []
    for method,count in [('control',4)]+options:
        sim,h = forced.resume(root,t,cache)
        assert digest(sim.state())==checks[t]
        original = sim._surface[1]
        instrument(sim,Consistent)
        sim.method = method
        sim.p['erosion_substeps'] = count
        sim.p['threads'] = 2
        assert not sim.p['basin_to_continent']
        h,info = forced.drive(sim,h,root/'stages',t)
        d = sim.diagnostic
        if method=='control':
            assert digest(sim.state())==checks[t-1]
            q = mask(sim.g,p,'Amazon')&(p['key'][t]>=0)
            node = 8429 if not old and t in (22,23) else pool(sim.g,p,q,t,original,sim._surface[1])
        water(sim)
        record = measure(sim.g,p,q,node,t-1,method,sim._surface[1],sim.sea_level)
        for stage in ('pre','post'):
            record.update({k:v for k,v in d.items() if k.startswith(stage+'_')})
        difference = sim.g.area@(d['cut']+d['deposit'])/1e9
        assert abs(difference)<1
        record.update(count=count,peak=sim._surface[1].max(),min_crust=sim.world['thick'].min(),
                      delta=sim.loading_sea_level-sim.sea_level,
                      pre_delta=d['pre_load']-d['pre_level'],
                      cut=sim.g.area@d['cut']/1e9,sed=sim.g.area@d['deposit']/1e9,
                      balance=difference)
        rows.append(record)
        print(folder.name,method,count,*[round(float(record[k]),3) for k in
              ['sill','main','pre_delta','delta','peak']],flush=True)
        save(folder/'gates.csv',rows)
        del sim,h


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=int)
    p.add_argument('age',type=int)
    p.add_argument('--tag',default='')
    p.add_argument('--full',action='store_true')
    args = p.parse_args()
    opts = [(k,4) for k in ('pre','post','both','through','each')]
    opts.extend([('each',n) for n in ([8,16,32] if args.full else [8,16])])
    event(args.history,args.age,opts,args.tag)
