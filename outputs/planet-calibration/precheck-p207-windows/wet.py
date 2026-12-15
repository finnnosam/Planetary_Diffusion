"""Compare pre-cut and finished wet masks in time and in controlled replays."""
import argparse
import csv
import json
import numpy as np

from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_window_branch import simulate
from scripts.earth_windows import ROOT,CACHE,OUT,forced,reference,digest,water
from scripts.earth_event_replay import ROOT as OLD, OUT as LEGACY
from scripts.earth_event_atlas import save,coords,main_water
from erosion import mask,pool,measure


def budgets(sim,reg,prior,name):
    g = sim.g
    t = int(-sim.t)
    pre,commit,earlier = prior
    now = sim._surface[1]<0
    now_main = main_water(sim._surface[1],g)
    mic = sim.z_last<0
    p = sim.p
    k = p['rho_water']/(p['rho_mantle']-p['rho_water'])
    air = sim.mantle.air(sim.t)
    d = (commit.astype(float)-pre)*k*air
    n = reg.paths
    items = [('world',slice(None),g.area/1e12)]
    w = n['world'][t]
    for key,r in reg.masks.items():
        m = r&(n['key'][t]>=0)
        items.append((key,w[m],reg.a[m]))
    for key,j,a in items:
        yield dict(age=t,region=key,area=a.sum(),arm=name,pre=a@(pre[j]!=now[j]),post=a@(commit[j]!=now[j]),
                   pre_error=a@(pre[j]!=mic[j]),post_error=a@(commit[j]!=mic[j]),
                   mismatch=a@(pre[j]!=commit[j]),actual_gap=a@(mic[j]!=now[j]),
                   flicker=(a@((earlier[j]!=commit[j])&(earlier[j]==now[j]))) if earlier is not None else np.nan,
                   direction=a@d[j]/a.sum(),amplitude=a@abs(d[j])/a.sum(),
                   raw=a@now[j],marine_main=a@now_main[j],isolated=a@(now[j]&~now_main[j]))


def window(age,until,label,*,count=4):
    reg = None
    history,results = [],[]
    def initialise(sim,hosts,folder):
        nonlocal reg
        sim.p['erosion_substeps'] = count
        reg = Regions(sim.g)

    def before(sim, hosts, t):
        if label=='post':
            # This run changes only the mask used at mantle advance.
            sim.z_last = sim._surface[1]

    def after(sim,h,st,row,out):
        if history:
            p,z = history[-1]
            earlier = history[-2][1] if len(history)>1 else None
            results.extend(budgets(sim,reg,(p,z,earlier),label))
            expected = sim.mantle.topography(sim.t,z if label=='post' else p)
            np.testing.assert_array_equal(sim.dyn,expected)
            d = sim.diagnostic
            row['solid_residual'] = sim.g.area@(d['cut']+d['deposit'])/1e9
        history.append((sim.z_last<0 if hasattr(sim,'z_last') else np.zeros(sim.g.size,bool),sim._surface[1]<0))
        if len(history)>2:
            history.pop(0)

    target = f'wet-{age}-{until}-{count}-{label}'
    out = simulate(target,age,until,initialise=initialise,before=before,after=after,keep=[k for k in (23,22,21,20) if until<=k<=age],
                   collect_maps=True,expect=reference() if label=='pre' and count==4 else None)
    save(out/'flags.csv',results)


def local(history,age,region,items):
    old = history==198
    root,folder,paths = (OLD,LEGACY/'51',LEGACY) if old else (ROOT,CACHE,OUT)
    with np.load(paths/'paths.npz') as d:
        p = {k:d[k] for k in ('modern','world','key')}
    checks = {}
    forced.verify(root,'forced',age,age-1,restart_folder=folder,
                  observe=lambda s,h,st:checks.update({int(-s.t):digest(st)}))
    if not old:
        assert checks[age-1]==reference()[str(age-1)]
    rows = []
    for n,label in [(4,'control')]+items:
        sim,h = forced.resume(root,age,folder)
        assert digest(sim.state())==checks[age]
        sim.p['erosion_substeps'] = n
        g = sim.g
        x,y = coords(g.xyz)
        area = (x>=-85)&(x< -35)&(y>=-45)&(y<12)
        pre = sim.z_last.copy()
        z0 = sim._surface[1]
        if label=='post':
            sim.z_last = z0
        elif label=='local':
            sim.z_last = np.where(area,z0,pre)
        elif label=='remote':
            sim.z_last = np.where(area,pre,z0)
        instrument(sim)
        h,info = forced.drive(sim,h,root/'stages',age)
        water(sim)
        z1 = sim._surface[1]
        if label=='control':
            assert digest(sim.state())==checks[age-1]
            q = mask(g,p,region)&(p['key'][age]>=0)
            node = 8429 if not old and age in (22,23) else pool(g,p,q,age,z0,z1)
            dyn = sim.dyn
        d = sim.diagnostic
        r = measure(g,p,q,node,age-1,label,z1,sim.sea_level)
        r.update(count=n,peak=z1.max(),min_crust=sim.world['thick'].min(),
                 solid_km3=g.area@(d['cut']+d['deposit'])/1e9,
                 changed_mkm2=g.area[sim.dyn!=dyn].sum()/1e12)
        print(history,age,n,label,round(r['sill'],1),round(r['main'],3),round(r['raw'],3),flush=True)
        rows.append(r)
        save(OUT/f'wet-site-{history}-{age}.csv',rows)
        del sim,h


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['site','window'])
    p.add_argument('age',type=int)
    p.add_argument('--history',type=int,default=206)
    p.add_argument('--until',type=int,default=0)
    p.add_argument('--region',default='Amazon')
    p.add_argument('--count',type=int,default=4)
    p.add_argument('--arms',nargs='+',default=['pre','post'])
    args=p.parse_args()
    if args.action=='site':
        items = [(4,'post'),(4,'local'),(4,'remote'),(8,'post'),(16,'post')]
        local(args.history,args.age,args.region,items)
    else:
        for label in args.arms:
            window(args.age,args.until,label,count=args.count)
