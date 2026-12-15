"""Condition the initial columns, keeping the live support and subsequent stages fixed."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch
import numpy as np

from planet_tectonics.start import start_sediment,_wcorr,_nscore
from planet_tectonics.params import EARTH_STABLE_SED_BARE
from scripts import historical_start as hs
from scripts.earth_relief import _solve,install
from scripts.earth_window_read import Regions
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import Depth,local_metrics
from scripts.earth_windows import ROOT,OUT,digest,water
from scripts.earth_event_atlas import save
from inversion import FOLDER,goal

DEST=FOLDER/'prior'
CASES=('original','inversion','cover','both','pairs')


def inputs(s):
    # The measured start includes the floating cos(pi/2) trace of
    # knot 0, even when the later residual uses the arc clock.
    np.testing.assert_allclose(s.mantle.air(-250),s.mantle.measured[1],rtol=0.,atol=1.e-12)
    np.testing.assert_array_equal(s.dyn,s.mantle.topography(-250))
    np.testing.assert_array_equal(s.mantle.flow.h_air,0.)
    assert s.t==-250 and s.mantle.flow.record.total_mass()==0.
    return s.mantle.air(-250).copy()


def restore(s,thick,sed,sea,settle):
    # Unfitted fields can leave a discrepancy in the lagged sea immediately
    # after replacing the draw. Resolve it before the first motion.
    cont=s.world['cont']
    for pl in s.plates:
        pl.sed[cont]=sed[cont]
        pl.rock[cont]=sed[cont]
    install(s,thick,sea)
    first=s.sea_level
    for i in range(30):
        if not settle or abs(s.sea_level-s.loading_sea_level)<1.e-6:
            break
        s.commit_surface()
    else:
        raise ValueError('Water iteration did not settle')
    water(s)
    return first,i


def check():
    DEST.mkdir(parents=True,exist_ok=True)
    s,_=hs.historical(ROOT/'initial.npz',0,sim_class=hs.Driven)
    draw=inputs(s)
    base=goal(s)
    reg=Regions(s.g)
    with np.load(FOLDER/'initial-0.npz') as data:
        np.testing.assert_array_equal(data['target'],base)
        np.testing.assert_array_equal(data['field'],s.mantle.measured[1])
    fixed={k:s.world[k].copy() for k in ('thick','sed','therm','cont','born')}
    del s
    rows=[]
    local=[]
    for mode in CASES:
        obs={}
        def place(crust,a,xyz,c,rng,p,bare):
            if mode in ('cover','both'):
                bare=bare-draw[c]
            x,y=(_nscore(z,a) for z in (crust,bare))
            r=_wcorr(x,y,a)
            u,v=EARTH_STABLE_SED_BARE
            R=(u*u+v*v-2.*u*v*r)/(1.-r*r)
            assert np.isfinite(R) and R<.99
            obs.update(r=r,R2=R)
            return start_sediment(crust,a,xyz,c,rng,p,bare=bare)
        with patch.object(hs,'start_sediment',place):
            s,_=hs.historical(ROOT/'initial.npz',0,sim_class=hs.Driven)
        np.testing.assert_array_equal(inputs(s),draw)
        for k,v in fixed.items():
            if k!='sed' or mode not in ('cover','both'):
                np.testing.assert_array_equal(s.world[k],v)
        c=s.world['cont']
        sed=s.world['sed'].copy()
        w=s.g.area[c]
        a=w/w.sum()
        swell=s.mantle.swells(-250)
        if mode=='pairs':
            pair=[]
            sea=[]
            for i in range(1,4):
                with np.load(FOLDER/f'initial-{i}.npz') as d:
                    trial=d['field']+np.cos(np.pi/2.)*s.mantle.measured[0]
                    p=d['thick']
                    u=json.loads(str(d['fit']))
                s.dyn=swell-trial
                np.testing.assert_allclose(s.dyn+trial,swell,atol=1.e-12)
                n,v=_solve(s,c,w,base)
                pair.extend([p,n])
                sea.extend([u['sea_m'],v['sea_m']])
                print('opposites',i,round(u['rms_m'],2),round(v['rms_m'],2),flush=True)
            T=np.mean(pair,axis=0)
            s.dyn=swell
            level=np.mean(sea)
            f=0
            del pair
        else:
            if mode in ('inversion','both'):
                s.dyn=swell
            T,fit=_solve(s,c,w,base)
            level=fit['sea_m']
            f=fit['rms_m']
        initial=T.copy()
        if mode=='original':
            with np.load(FOLDER/'initial-0.npz') as b:
                np.testing.assert_array_equal(initial,b['thick'])
                check=str(b['signature'])
        s.dyn=s.mantle.topography(-250)
        first,n=restore(s,T,sed,level,mode in ('inversion','both','pairs'))
        z=s._surface[1]
        if mode=='original':
            assert digest(s.state())==check
        live=(a@((z[c]-base)**2))**.5
        a0=fixed['sed'][c]
        under=s.g.area[c&(z<=0)].sum()/1.e12
        row=dict(arm=mode,**obs,mean_sed=a@sed[c],sed_change=a@(sed[c]-a0),mae_sed=a@abs(sed[c]-a0),
                 mean_T=a@T[c],pre=a@fixed['thick'][c],volume=100.*(a@T[c]/(a@fixed['thick'][c])-1.),
                 water=water(s),fitted=f if mode!='pairs' else np.nan,actual=live,first=first,it=n,
                 sea=s.sea_level,wet=under,minimum=T[c].min(),maximum=T[c].max())
        rows.append(row)
        print(mode,'R2',round(obs['R2'],4),'target,live',round(f,1),round(live,1),'V',round(row['volume'],3),'iteration',n,flush=True)
        q=reg.paths['world'][250]
        for name,m,stat in local_metrics(reg,250,z[q]):
            j=q[m]
            weight=reg.a[m]/stat['area']
            local.append(dict(arm=mode,region=name,**stat,T=weight@T[j],sed=weight@sed[j],
                              uplift=weight@draw[j],bed=stat['z']+s.sea_level))
        save(DEST/'regional.csv',local)
        save(DEST/'initial.csv',rows)
        np.savez_compressed(DEST/f'{mode}.npz',thick=initial,sed=sed,sea=level,hash=digest(s.state()))
        del s


def run(mode):
    depth=Depth(0)
    def init(s,h,out):
        with np.load(DEST/f'{mode}.npz') as d:
            before=inputs(s)
            restore(s,d['thick'],d['sed'],float(d['sea']),mode in ('inversion','both','pairs'))
            np.testing.assert_array_equal(before,inputs(s))
            assert digest(s.state())==str(d['hash'])
    def after(s,h,st,row,out):
        depth(s,h,st,row,out)
        if s.t==0:
            w=depth.reg.paths['world'][0]
            np.savez_compressed(out/'floor-000.npz',z=s._surface[1][w],crust=s.world['thick'][w],
                    bulk=s._surface[2][w],cont=s.world['cont'][w],lith_age=-s.world['therm'][w])
    simulate('prior-'+mode,250,initialise=init,after=after,gates=False,keep=(250,210,200,199,150,130,90,51,30,20,10),
             stride=2,collect_maps=True)
    from crust import compare
    compare('prior-'+mode)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=('check',*CASES[1:]),nargs='+')
    args=parser.parse_args()
    for name in args.case:
        check() if name=='check' else run(name)
