"""Wet-flag hysteresis at fixed load, independent moving-sea and pressure checks."""
import argparse
import copy
import numpy as np
from planet_tectonics.isostasy import sea_level_for_volume
from planet_tectonics.lithosphere import submerged_increment
from scripts.earth_event_atlas import save
from scripts.earth_window_branch import departure
from scripts.earth_window_floor import dry_budget
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT,ROOT,forced,digest,reference,water


def state(t):
    s,h,_=departure(t or 1)
    if not t:
        h,info=forced.drive(s,h,ROOT/'stages',1)
        assert digest(s.state())==reference()['0']
    water(s)
    return s


def pressure(b,air,p,apply,guess,*,tol=1.e-5):
    """Incremental pressure balance, relative to the plate before the dynamic increment."""
    rm,rw=p['rho_mantle'],p['rho_water']
    normal = rm*air-rw*np.minimum(b,0.)
    y=guess
    for i in range(40):
        new=b+apply(normal+rw*np.minimum(y,0.))
        error=np.max(abs(new-y))
        if error<tol:
            return new,i+1,error
        y=new
    raise ValueError(f'Pressure did not settle, max residual {error:g}')


def limits(p):
    rm,rw=p['rho_mantle'],p['rho_water']
    k=rm/(rm-rw)
    a=np.linspace(-1000,1000,151)
    b=np.linspace(-1800,1800,129)[:,None]+0.*a
    y=b+submerged_increment(b,a,p)
    for guess in [b+a,b+k*a]:
        found,_,_=pressure(b,a,p,lambda m:m/rm,guess,tol=1.e-9)
        np.testing.assert_allclose(found,y,rtol=1.e-12,atol=1.e-7)
        np.testing.assert_allclose(found[0],(b+k*a)[0],atol=1.e-7)
        np.testing.assert_allclose(found[-1],(b+a)[-1],atol=1.e-7)


def run(t,methods):
    s=state(t)
    reg=Regions(s.g)
    p=s.p
    limits(p)
    g=s.g
    fields=dry_budget(s,s.state())
    load=s.loading_sea_level
    level=s.sea_level
    wet_force=s.mantle.topography(s.t,np.ones(g.size,bool))
    dry_force=s.mantle.topography(s.t,None)
    y=fields['z']
    a=fields['air']
    c=fields['cooling']
    base=submerged_increment(np.zeros_like(y),fields['column']-load,p)
    def post(dyn):
        u=base+dyn
        return u+submerged_increment(u,c,p)
    def solve(h):
        sea=sea_level_for_volume(h+load,g.area,p['water_volume_km3']*1e9)
        z=h+load-sea
        np.testing.assert_allclose(g.area@np.maximum(-z,0.)/1e9,p['water_volume_km3'],rtol=1.e-8)
        return z,sea
    np.testing.assert_allclose(post(s.dyn),y+level-load,atol=1.e-7)
    w=reg.paths['world'][t]
    groups = {name:mask&(reg.paths['key'][t]>=0) for name,mask in reg.masks.items()}
    focus = list(('Australia','Amazon','Parana','Europe'))
    scope = np.isin(np.arange(g.size),w[np.logical_or.reduce([groups[key] for key in focus])])
    out=OUT/f'equilibrium-{t}'
    out.mkdir(exist_ok=True)
    timeline,rows,balances=[],[],[]
    cache={'z':y[w].astype('f4')}
    b=post(0.)
    exact=b+submerged_increment(b,a,p)
    one,sc=solve(exact)
    cache['continuous']=one[w].astype('f4')
    if 'fixed' in methods or 'free' in methods:
        for method in ('fixed','free'):
            if method not in methods:
                continue
            for label,m in [('basins',scope),('world',np.ones(g.size,bool))]:
                trials=[]
                for first in [False,True]:
                    f=copy.copy(s)
                    f.sea_level=load
                    flags=np.full(g.size,first)
                    previous=None
                    stable=np.ones(g.size,bool)
                    cycle=np.ones(g.size,bool)
                    for n in range(20):
                        current=np.where(m,np.where(flags,wet_force,dry_force),s.dyn)
                        if method=='free':
                            f.dyn=current
                            z,_,sea=f.surface()
                            residual=sea-f.sea_level
                            f.sea_level=sea
                        else:
                            z,sea=solve(post(current))
                            residual=sea-load
                        active=z<0
                        if n>=15:
                            stable&=flags==active
                            cycle&=(flags!=active)&(previous==active)
                        timeline.append(dict(age=t,iteration=n+1,scope=label,policy=method,start=first,
                            sea=sea,residual=residual,switch=g.area[m&(flags!=active)].sum()/1.e12))
                        previous,flags=flags,active
                    trials.append((z,stable,cycle,sea))
                (dry,d,c0,sd),(wet,e,c1,sw)=trials
                cache[method+'_'+label+'_dry']=dry[w].astype('f4')
                cache[method+'_'+label+'_wet']=wet[w].astype('f4')
                for name in focus+['world']:
                    idx,weight=(w[groups[name]],reg.a[groups[name]]) if name!='world' else (m,g.area[m]/1.e12)
                    avg=lambda u:weight@u[idx]/weight.sum()
                    area=lambda u:weight@u[idx]
                    both=d&e&(dry>0)&(wet<0)
                    rows.append(dict(age=t,region=name,policy=method,scope=label,area=weight.sum(),
                        stable=area(both),either_cycles=area(c0|c1),unsettled=area(~((d|c0)&(e|c1))),
                        dry=avg(dry),wet=avg(wet),dry_sea=sd,wet_sea=sw,
                        max_move=np.max(abs(dry-wet)[idx]),control=avg(y),continuous=avg(one),
                        dry_area=area(dry<=0),wet_area=area(wet<=0),recovered=area((one>0)&(y<=0)&both)))
                print(t,method,label,[(v['region'],round(float(v['stable']),3)) for v in rows[-5:]],flush=True)
                save(out/'conditions.csv',rows)
                save(out/'timeline.csv',timeline)
    if 'pressure' in methods:
        dry=s.flex_dry.deflection
        rm,rw=p['rho_mantle'],p['rho_water']
        fixed,steps,err=pressure(b,a,p,dry,b+a)
        other,steps2,err2=pressure(b,a,p,dry,b+a*rm/(rm-rw))
        np.testing.assert_allclose(fixed,other,atol=.01,rtol=0.)
        check=lambda u:b+dry(rm*a+rw*(np.minimum(u,0.)-np.minimum(b,0.)))-u
        actual=check(fixed)
        assert np.max(abs(actual))<.01
        z,sea=solve(fixed)
        cache['pressure']=z[w].astype('f4')
        readings = dict(balance=actual,lagged=check(y+level-load),local=check(exact))
        for name in list(groups)+['world']:
            idx,weight=(w[groups[name]],reg.a[groups[name]]) if name!='world' else (slice(None),g.area/1.e12)
            avg=lambda u:weight@u[idx]/weight.sum()
            area=lambda u:weight@u[idx]
            balances.append(dict(age=t,region=name,n=steps,other=steps2,maximum=abs(actual).max(),
                  sea=sea,z=avg(z),control=avg(y),continuous=avg(one),depth=avg(np.maximum(-z,0.)),
                  wet=area(z<=0),low=area((z>0)&(z<=200)),largest_difference=np.max(abs(z-one)[idx]),
                  **{key:avg(abs(term)) for key,term in readings.items()}))
        print(t,'incremental equilibrium',steps,steps2,err,np.max(abs(fixed-other)),flush=True)
        save(out/'balance.csv',balances)
    np.savez_compressed(out/'cohorts.npz',**cache)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ages',type=int,nargs='+')
    p.add_argument('--methods',nargs='+',default=['fixed','free','pressure'])
    args=p.parse_args()
    for t in args.ages:
        run(t,args.methods)
