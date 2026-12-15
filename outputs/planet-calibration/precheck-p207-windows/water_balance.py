"""Check low-cost incremental water and stress balances on actual prescribed surfaces."""
import argparse
import time
import numpy as np

from planet_tectonics.isostasy import sea_level_for_volume
from planet_tectonics.surface import displaced_surface
from planet_tectonics.lithosphere import submerged_increment
from scripts.earth_window_read import Regions
from scripts.earth_window_floor import dry_budget
from scripts.earth_event_atlas import save
from scripts.earth_windows import OUT
from equilibria import state,pressure


def fast(base,air,rm,rw,dry,wet,method):
    if method=='one':
        q=rm/(rm-rw)
        u=base-rw/rm*np.minimum(base,0.)+air
        return base+dry.deflection(rm*air+rw*(q*np.minimum(u,0.)-np.minimum(base,0.)))
    y=displaced_surface(base,0.,-rm*air,rm,rw,dry,wet)
    if method=='two':
        return y
    if method=='three':
        return base+dry.deflection(rm*air+rw*(np.minimum(y,0.)-np.minimum(base,0.)))
    raise ValueError(method)


def check(t):
    s=state(t)
    p=s.p
    rm,rw=p['rho_mantle'],p['rho_water']
    b=dry_budget(s,s.state())
    load=s.loading_sea_level
    base=submerged_increment(np.zeros_like(s.dyn),b['column']+b['cooling']-load,p)
    air=b['air']
    dry,wet=s.flex_dry,s.flex_wet
    def residual(y):
        return base+dry.deflection(rm*air+rw*(np.minimum(y,0.)-np.minimum(base,0.)))-y
    def sea(y):
        return sea_level_for_volume(y+load,s.g.area,p['water_volume_km3']*1.e9)
    exact,n,err=pressure(base,air,p,dry.deflection,base+air)
    assert np.max(abs(residual(exact)))<.01
    reference=sea(exact)
    location=Regions(s.g)
    weights={'world':(slice(None),s.g.area/1.e12)}
    for name,mask in location.masks.items():
        m=mask&(location.paths['key'][t]>=0)
        weights[name]=location.paths['world'][t][m],location.a[m]
    rows=[]
    rates={}
    for method in ('lagged','continuous','one','two','three'):
        if method=='lagged':
            y=s._surface[1]+s.sea_level-load
        elif method=='continuous':
            y=base+submerged_increment(base,air,p)
        else:
            zero=fast(base,np.zeros_like(air),rm,rw,dry,wet,method)
            np.testing.assert_allclose(zero,base,atol=1.e-7,rtol=0)
            start=time.perf_counter()
            y=fast(base,air,rm,rw,dry,wet,method)
        duration=time.perf_counter()-start if method in ('one','two','three') else 0.
        solved=sea(y)
        z=y+load-solved
        np.testing.assert_allclose(np.maximum(-z,0.)@s.g.area/1e9,p['water_volume_km3'],rtol=1.e-8)
        d=abs((exact-reference)-(y-solved))
        change=(z<=0)!=(exact+load<=reference)
        res=abs(residual(y))
        for region,(k,a) in weights.items():
            u=d[k]
            order=np.argsort(u)
            top=u[order[np.searchsorted(np.cumsum(a[order]),.99*a.sum())]]
            r=a@res[k]/a.sum()
            rates[(region,method)]=r
            mae=a@u/a.sum()
            passes=(mae<2. and abs(solved-reference)<.5 and
                    (rates[region,'lagged']<=10 or rates[region,'lagged']>10*r) and
                    (region!='world' or
                      (top<8. and u.max()<40. and mae<1. and r<.5*rates[region,'continuous'])))
            rows.append(dict(age=t,region=region,method=method,msealevel=solved-reference,
                     mae=mae,p99=top,worst=u.max(),residual=r,maximum=res[k].max(),
                     wet=a@(z[k]<=0),sign=a@change[k],passed=passes,seconds=duration))
            if region=='world':
                print(t,method,*[round(float(v),5) for v in
                       (solved-reference,mae,top,u.max(),r,duration)],passes,flush=True)
    out=OUT/f'equilibrium-{t}'
    out.mkdir(exist_ok=True)
    save(out/'approximation.csv',rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ages',type=int,nargs='+')
    args=p.parse_args()
    for t in args.ages:
        check(t)
