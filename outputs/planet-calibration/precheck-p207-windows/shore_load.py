"""Test water-work consistency for a given historical sequence of support fields."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np
from planet_tectonics.isostasy import sea_level_for_volume
from scripts.earth_windows import reference
from scripts.earth_window_floor import Depth,dry_budget,local_metrics
from scripts.earth_window_branch import simulate
from scripts.earth_event_atlas import save
from future import redraw


def compare(s,st,r,mode,prior):
    t = int(-s.t)
    b = dry_budget(s,st)
    p = s.p
    q = 1.-p['rho_water']/p['rho_mantle']
    load = s.loading_sea_level
    def G(u):
        return np.where(u<0,q*u,u)
    def F(u):
        return np.where(u<0,u/q,u)
    u = F(b['column']-load)
    air = b['rest']+b['placed']
    nominal = b['air']
    plain = b['column']-load+b['cooling']
    effective = F(plain+nominal)
    def flag(wet):
        return F(G(u+np.where(wet,air/q,air)+b['swell'])+b['cooling'])
    def solve(h):
        level = sea_level_for_volume(h+load,s.g.area,p['water_volume_km3']*1e9)
        return h+load-level,level
    low,high = flag(False),flag(True)
    # Test restoration with the previous erosion mask and the declared rule.
    z=s._surface[1]
    y = flag(prior)
    check = effective if mode=='continuous' else y
    np.testing.assert_allclose(check+load,z+s.sea_level,atol=1.e-6)
    np.testing.assert_allclose(G(effective)-plain,nominal,atol=1.e-6)
    # Change just the ambiguous columns (the two maps choose opposite
    # starting flags on those sites). Solve an independent sea in each.
    possible = ((low+load>=s.sea_level)!=(high+load>=s.sea_level))
    zd,sd = solve(np.where(possible,low,y))
    zw,sw = solve(np.where(possible,high,y))
    stable = possible&(zd>0)&(zw<0)
    cycle = possible&(zd<0)&(zw>0)
    zl,sl = solve(y)
    zc,sc = solve(effective)
    same,ss = solve(flag(z<0))
    restored = (zl<=0)&(zc>0)
    lost = (zl>0)&(zc<=0)
    where = r.paths['world'][t]
    for name,m,row in local_metrics(r,t,z[where]):
        w = where[m]
        a = r.a[m]
        def avg(v):
            return a@v[w]/a.sum()
        def area(v):
            return a@v[w]
        yield dict(age=t,region=name,mode=mode,sea=s.sea_level,lagged=avg(zl),continuous=avg(zc),
                   corrected=avg(same),all_wet=avg(zw),all_dry=avg(zd),height=avg(z),
                   stable=area(stable),flip=area(cycle),land=area(restored),water=area(lost),
                   overlap=area(restored&stable),stable_wet=area(stable&(zl<=0)),
                   flag=avg(b['flag']),work=avg(G(y)-plain-nominal),
                   wet_error=avg(abs(G(y)-plain-nominal)),area=row['area'],
                   sea1=sl,sea2=sc,sea3=ss,sea_d=sd,sea_w=sw,
                   lag_depth=avg(np.maximum(-zl,0.)),cont_depth=avg(np.maximum(-zc,0.)))
    if t in (0,10,20,30,114,110,210):
        print(t,mode,'stable signs / oscillation Mkm2',(s.g.area@stable)/1e12,(s.g.area@cycle)/1e12,flush=True)


def run(job):
    age,end,mode,draw = job
    masks = []
    results = []
    name = f'water-{age}-{mode}'+(f'-{draw}' if draw else '')
    depth = Depth(end)
    def init(s,h,out):
        if draw:
            details = redraw(s,draw,False)
            (out/'conditioning.json').write_text(json.dumps(details))
    def before(s,h,t):
        masks[:] = [s.z_last<0]
        if mode=='continuous':
            s.p['mantle_water_rule'] = mode
    def after(s,h,st,row,out):
        depth(s,h,st,row,out)
        if s.t>-age:
            results.extend(compare(s,st,depth.reg,mode,masks[0]))
        if s.t==-end:
            save(out/'sign.csv',results)
    simulate(name,age,end,initialise=init,before=before,after=after,gates=False,
             expect=reference() if mode=='control' and not draw else None,
             collect_maps=True,keep=(210,114,30,20,10),stride=2)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('end',type=int)
    p.add_argument('modes',nargs='+',choices=['control','continuous'])
    p.add_argument('--paired',action='store_true')
    p.add_argument('--workers',type=int,default=1)
    args=p.parse_args()
    jobs=[(args.age,args.end,mode,i) for i in (range(1,7) if args.paired else [0]) for mode in args.modes]
    if args.workers==1:
        for job in jobs:
            run(job)
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(run,jobs))
