"""Identical-forcing comparison of direct water work and changed columns after emergence."""
import copy
import json

import numpy as np

from scripts.earth_event_atlas import save
from scripts.earth_window_branch import departure
from scripts.earth_window_floor import local_metrics,metrics,dry_budget
from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_windows import OUT,advance,reference,digest,forced,water


def shadow(s,sed):
    f=copy.copy(s)
    f.p={**s.p,'mantle_water_rule':'continuous'}
    f.dyn=s.mantle.topography(s.t,None)
    f.sea_level=s.loading_sea_level
    z,_,sea=f.surface(sed=sed)
    np.testing.assert_allclose(f.g.area@np.maximum(-z,0.)/1e9,f.p['water_volume_km3'],rtol=1.e-8)
    return z,sea


def step(a,b,reg,details,events,out):
    t=int(-a.t)
    # A: ordinary history. B: continuous from 51 Ma, including erosion.
    # Apply the continuous water law to both, swapping only sediment in both directions.
    z0=a._surface[1]
    z1=b._surface[1]
    u0,u1=a.world['sed'],b.world['sed']
    l,sea_l=shadow(a,u0)
    m,sea_m=shadow(a,u1)
    n,sea_n=shadow(b,u0)
    h,sea_h=shadow(b,u1)
    np.testing.assert_array_equal(z1,h)
    np.testing.assert_equal(b.sea_level,sea_h)
    w=reg.paths['world'][t]
    bu,be=dry_budget(a,a.state()),dry_budget(b,b.state())
    alt={key:be[key]-bu[key] for key in ('air','placed','swell','rest','flag','cooling','column','immersed')}
    ds0=a.sea_level
    sea_sed=.5*(sea_h-sea_n+sea_m-sea_l)
    sea_else=sea_h-sea_l-sea_sed
    dz_sed=.5*(h-n+m-l)
    dz_other=h-l-dz_sed
    d,e=a.diagnostic,b.diagnostic
    stuff=dict(z0=z0,instant=l,later=h,direct=l-z0,sediment=dz_sed,remainder=dz_other,
        sed_first=m-l,sed_last=h-n,bed_sed=dz_sed+sea_sed,bed_other=dz_other+sea_else,
        pre=e['pre']-d['pre'],cut=e['cut']-d['cut'],deposit=e['deposit']-d['deposit'],
        solid=u1-u0,thick=b.world['thick']-a.world['thick'],initial=e['initial_sed']-d['initial_sed'],
        delta_bulk=b._surface[2]-a._surface[2],**alt)
    np.testing.assert_allclose(z0+stuff['direct']+stuff['sediment']+stuff['remainder'],h,atol=1.e-7)
    transitions=dict(recovered=(l>0)&(z0<=0),lost=(l<=0)&(z0>0),sunk=(l>0)&(h<=0),
                     gained=(l<=0)&(h>0),kept=(z0<=0)&(l>0)&(h>0),
                     falling=(l>0)&(h<=0)&(n>0),own=(a.owner==b.owner),same=a.world['cont']==b.world['cont'])
    fields={key:x[w] for key,x in stuff.items()}
    for name,use,site in local_metrics(reg,t,h[w]):
        area=reg.a[use]
        j=w[use]
        kw=dict(age=t,region=name,old=ds0,now=sea_h,frozen=sea_l,sea_sed=sea_sed,sea_else=sea_else,
                loading=b.loading_sea_level-a.loading_sea_level)
        for case,x in [('actual',z0),('frozen',l),('sed_only',m),('replace_sed',n),('evolved',h)]:
            details.append(dict(case=case,**kw,**metrics(x[j],area,reg.ref[use])))
        signs={key:area@x[j] for key,x in transitions.items()}
        for focus,selector in [('all',np.ones(len(area),bool)),('sunk',transitions['sunk'][j]),
                               ('recovered',transitions['recovered'][j]),('kept',transitions['kept'][j]),
                               ('gain',transitions['gained'][j]),('remained',(h[j]<=0)&(z0[j]<=0))]:
            if not selector.any():
                continue
            weight=area*selector
            terms={k:weight@x[use]/weight.sum() for k,x in fields.items()}
            events.append(dict(**kw,focus=focus,area=weight.sum(),**signs,**terms))
    if t in [50,40,30,20,10,5,0]:
        np.savez_compressed(out/f'work-{t:03}.npz',**{k:x.astype('f4') for k,x in fields.items()})
        save(out/'shadows.csv',details)
        save(out/'work.csv',events)
        print(t,sea_l,sea_h,np.max(abs(alt['air'])),flush=True)


def maps():
    """Extra native displays at 50 and 40 Ma, checked against the stored paired reads."""
    s,h,_=departure(51)
    reg=Regions(s.g)
    out=OUT/'water-51-continuous'
    rows=[json.loads(v) for v in (out/'log.jsonl').read_text().splitlines()]
    s.p['mantle_water_rule']='continuous'
    for age in range(51,40,-1):
        instrument(s,Steps)
        h,info=advance(s,h,None,age)
        st=s.state()
        assert dict(**forced.monitor(s,st),sea=s.sea_level,water=water(s),**info,
                    **forced.erosion_peak(s,st))==rows[52-age]
        if age in [51,41]:
            t=age-1
            with np.load(OUT/f'work-51/work-{t:03}.npz') as data:
                np.testing.assert_array_equal(st['elevation_m'][reg.paths['world'][t]],data['later'])
            np.savez_compressed(out/f'{t:03}.npz',elevation_m=st['elevation_m'],
                                continental=st['continental'],sea=s.sea_level)


def run():
    A,ha,_=departure(51)
    B,hb,_=departure(51)
    reg=Regions(A.g)
    out=OUT/'work-51'
    out.mkdir(exist_ok=True)
    rows=[json.loads(v) for v in (OUT/'water-51-continuous/log.jsonl').read_text().splitlines()]
    hashes=reference()
    details,events=[],[]
    B.p['mantle_water_rule']='continuous'
    for age in range(51,0,-1):
        instrument(A,Steps)
        instrument(B,Steps)
        ha,_=advance(A,ha,None,age)
        hb,info=advance(B,hb,None,age)
        assert digest(A.state())==hashes[str(age-1)]
        water(A)
        st=B.state()
        log=dict(**forced.monitor(B,st),sea=B.sea_level,water=water(B),**info,**forced.erosion_peak(B,st))
        assert log==rows[52-age]
        path=OUT/f'water-51-continuous/{age-1:03}.npz'
        if path.exists():
            with np.load(path) as z:
                np.testing.assert_array_equal(st['elevation_m'],z['elevation_m'])
                np.testing.assert_array_equal(st['continental'],z['continental'])
        step(A,B,reg,details,events,out)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--maps',action='store_true')
    maps() if parser.parse_args().maps else run()
