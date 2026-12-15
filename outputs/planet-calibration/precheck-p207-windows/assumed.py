"""Known relief in the inverse calculation and the cover assumption made before it.

Only a measured scalar and published stable-cover prior enter historical
inference. No modern geography, sediment grid or Moho values go in.
"""
import argparse
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

from planet_earth.bird import earth_boundaries
from planet_earth.crust1 import C1,crust1_cell
from planet_earth.reference import ice_mask
from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from planet_reviews.interior_probe import GROUPS
from planet_landscape import graph_landscape as gl
from planet_tectonics import start
from planet_tectonics.params import EARTH_STABLE_SED_BARE
from scripts import historical_start as hs
from scripts.earth_relief import _solve,sample,continental_heights
from scripts.earth_event_atlas import boxes,coords,save
from scripts.earth_window_read import Regions
from scripts.earth_window_floor import local_metrics
from scripts.earth_windows import ROOT,OUT,digest,water
from inversion import FOLDER,goal
from prior import DEST,restore

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p184-modern'))
import predict
import score

HERE=OUT/'assumed'
MODES=('original','independent','top','empty')


def measurement(g):
    cell=crust1_cell(g)
    z=np.load(predict.REF/'earth-n217.npz')['elevation_m'].astype(float)
    sed=np.loadtxt(C1/'sedthk.xyz')[:,2][cell]*1000
    T=np.loadtxt(C1/'crsthk.xyz')[:,2][cell]*1000
    kinds=np.array([line.split() for line in (C1/'CNtype1-1.txt').read_text().splitlines() if line.strip()])
    stable=np.isin(kinds.ravel()[cell],GROUPS['Precambrian/platform'])
    distance=gl.distance_to(earth_boundaries(g),g.nbr,g.dist,5000.e3)
    base=(T>=20000.)&stable&(distance>500.e3)&~ice_mask(g)
    lon,lat=coords(g.xyz)
    masks=boxes(lon,lat)
    rows=[]
    for label,q in [('all',base),('other',base&~np.logical_or.reduce(list(masks.values()))),
                    ('east',base&(lon>=0)&~masks['Australia'])]:
        def corr(x):
            a=g.area[q]
            return start._wcorr(start._nscore(x[q],a),start._nscore(sed[q],a),a)
        from planet_tectonics.params import PARAMS
        b=z-sed*(1.-PARAMS['rho_sediment']/PARAMS['rho_mantle'])
        row=dict(name=label,sites=q.sum(),area=g.area[q].sum()/1.e12,top=corr(z),bare=corr(b),crust=corr(T-sed))
        rows.append(row)
        print(row,flush=True)
    np.testing.assert_allclose([rows[0]['crust'],rows[0]['bare']],EARTH_STABLE_SED_BARE,rtol=0,atol=.001)
    save(HERE/'coefficients.csv',rows)
    return rows[0]['top']


def capture(setup):
    state={}
    def read(crust,area,xyz,c,rng,p,bare):
        state.update(crust=crust.copy(),bare=bare.copy(),area=area.copy(),c=c.copy())
        return start.start_sediment(crust,area,xyz,c,rng,p,bare=bare)
    with patch.object(hs,'start_sediment',read):
        results=setup()
    return results,state


def cover(sim,prior,target,mode,draw,correlation):
    c=prior['c']
    np.testing.assert_array_equal(c,sim.world['cont'])
    a=prior['area']
    rng=np.random.default_rng([hs.SEED,9,207,draw] if draw else [hs.SEED,9])
    if mode=='original':
        values=start.start_sediment(prior['crust'],a,sim.g.xyz,c,rng,sim.p,bare=prior['bare'])
    elif mode=='empty':
        values=np.zeros_like(a)
    else:
        assert mode in ('top','independent')
        f=fields.random_field(sim.g.xyz,*start.EARTH_STABLE_SED_FIELD,rng)[c]
        r=correlation if mode=='top' else 0.
        rank=r*start._nscore(target,a)+np.sqrt(1.-r**2)*start._nscore(f,a)
        bulk=start.quantile_map(rank,a,q=start.EARTH_STABLE_CRUST_Q,target=start.EARTH_STABLE_SED_BULK_M)
        p=sim.p
        values=np.maximum(start._solid_thickness(bulk,p['phi0_continent'],p['compaction_c_continent_per_km']),0.)
    # Even at identity rotation the original world sums nine weighted
    # copies of the stored value. Retain the last bit for control replay.
    material=np.zeros(c.shape,np.float32)
    material[c]=values
    view=np.zeros(c.shape,float)
    for ws,cs,w in sim._tent.values():
        view[ws]=(material[cs].astype(float)*w).sum(axis=1)
    np.testing.assert_array_equal(view[c].astype(np.float32),material[c])
    return view[c]


def historical():
    (s,_),prior=capture(lambda:hs.historical(ROOT/'initial.npz',0,sim_class=hs.Driven))
    reg=Regions(s.g)
    c=prior['c']
    a=prior['area']
    target=goal(s)
    with np.load(FOLDER/'initial-0.npz') as f:
        np.testing.assert_array_equal(f['target'],target)
        expected,original=f['thick'],str(f['signature'])
    import csv
    with (HERE/'coefficients.csv').open() as f:
        r=float(next(csv.DictReader(f))['top'])
    initial=s.world['sed'].copy()
    rows=[]
    for mode in MODES:
        s.world['sed'][c]=cover(s,prior,target,mode,0,r)
        if mode=='original':
            np.testing.assert_array_equal(s.world['sed'],initial)
        T,fit=_solve(s,c,a,target)
        if mode=='original':
            np.testing.assert_array_equal(T,expected)
        z,bulk,level=predict.settled(s,T)
        water1=np.maximum(-z,0.)@s.g.area/1.e9
        assert abs(water1/1.335e9-1.)<1.e-6
        print(mode,fit['rms_m'],fit['volume_change_pct'],a@s.world['sed'][c]/a.sum(),flush=True)
        w=reg.paths['world'][250]
        for name,m,record in local_metrics(reg,250,z[w]):
            j=w[m]
            u=reg.a[m]/record['area']
            rows.append(dict(mode=mode,region=name,**record,thick=u@T[j],bulk=u@bulk[j],
                    initial=u@s.world['thick'][j],sed=u@s.world['sed'][j],support=u@s.dyn[j],
                    total=u@(T[j]+bulk[j]),sea=level,water=water1,rms=fit['rms_m'],
                    vol=fit['volume_change_pct'],mean_sed=a@s.world['sed'][c]/a.sum()))
        if mode!='empty':
            np.savez_compressed(HERE/f'{mode}.npz',thick=T,sed=s.world['sed'],sea=fit['sea_m'])
        save(HERE/'starting.csv',rows)
    del s
    for mode in MODES[:-1]:
        s,_=hs.historical(ROOT/'initial.npz',0,sim_class=hs.Driven)
        with np.load(HERE/f'{mode}.npz') as f:
            data=dict(f)
        restore(s,data['thick'],data['sed'],float(data['sea']),False)
        data['hash']=digest(s.state())
        if mode=='original':
            assert data['hash']==original
        else:
            np.savez_compressed(DEST/f'{mode}.npz',**data)
        print(mode,'checked',data['hash'][:10],water(s),flush=True)
        del s


def predictions():
    g=CubeSphere(217)
    rho=measurement(g)
    (s,z,_),prior=capture(lambda:predict.setup(g))
    c=prior['c']
    a=g.area[c]
    ref=reduce_grid(z[fields.equirect_nodes(g,720)],4)
    bare=s.surface(sed=np.where(c,0.,s.world['sed']))[0]
    rank=np.argsort(np.lexsort((bare[c],sample(ref,g.xyz[c]))))
    goals=dict(rank=continental_heights(rank,a,g.area.sum(),ref),zero=z[c])
    dyn=s.dyn.copy()
    rows=[]
    initial=s.world['sed'].copy()
    for fit,goal_z in goals.items():
        s.dyn=dyn if fit=='rank' else np.zeros(g.size)
        for i in (range(7) if fit=='rank' else [0]):
            answers={'z':z,'land':c&(z>0)&~ice_mask(g)}
            for mode in (MODES[:-1] if i else MODES):
                values=cover(s,prior,goal_z,mode,i,rho)
                s.world['sed'][c]=values
                if not i and mode=='original':
                    np.testing.assert_array_equal(s.world['sed'],initial)
                T,meta=_solve(s,c,a,goal_z)
                y,B,level=predict.settled(s,T)
                water1=np.maximum(-y,0.)@g.area/1.e9
                assert abs(water1/1.335e9-1.)<1.e-6
                answers[mode]=(T+B)/1000.
                answers[mode+'_sed']=B.astype('f4')
                if not i and mode=='original':
                    with np.load(predict.OUT/'predictions.npz') as f:
                        np.testing.assert_allclose(answers[mode],f[fit],rtol=0,atol=.001)
                        np.testing.assert_allclose(y,f[fit+'_elevation'],rtol=0,atol=.05)
                rows.append(dict(name=fit,draw=i,mode=mode,sea=level,water=water1,mean_sed=a@values/a.sum(),
                             thickness=a@T[c]/a.sum(),rms=meta['rms_m'],volume=meta['volume_change_pct']))
                print(fit,i,mode,round(meta['rms_m'],3),round(a@values/a.sum(),1),flush=True)
            np.savez_compressed(HERE/f'modern-{fit}-{i}.npz',**answers)
            save(HERE/'predictions.csv',rows)


def metrics():
    g=CubeSphere(217)
    sed=np.loadtxt(C1/'sedthk.xyz')[:,2][crust1_cell(g)]*1000
    detailed,summary=[],[]
    for fit in ['rank','zero']:
        for i in (range(7) if fit=='rank' else [0]):
            arms=MODES[:-1] if i else MODES
            with np.load(HERE/f'modern-{fit}-{i}.npz') as data:
                pred=dict(data)
            with np.load(predict.REF/'moho-independent-n217.npz') as obs:
                group=dict(score.matches(g,pred,obs,arms))
            for band in ('land','low','lowest'):
                mask=pred['land'].copy()
                ceiling={'land':np.inf,'low':500.,'lowest':200.}[band]
                mask &= pred['z']<=ceiling
                for v in arms:
                    each=[]
                    for site,k in group.items():
                        sel=k['z']<=ceiling
                        if sel.sum()>=3:
                            x=score.metrics(k,v,sel)
                            detailed.append(dict(fit=fit,draw=i,mode=v,region=site,band=band,**x))
                            if site in score.PRIMARY:
                                each.append(x['mae'])
                    assert len(each)==3
                    mae=np.average(abs(pred[v+'_sed'][mask]-sed[mask]),weights=g.area[mask])
                    row=dict(fit=fit,draw=i,mode=v,band=band,mae=np.mean(each),cover_mae=mae)
                    if band=='land':
                        paired=score.paired(group,v,'original')
                        print(fit,i,v,round(float(row['mae']),3),paired,flush=True)
                        row.update(delta=paired['mean'],lower=paired['interval'][0],upper=paired['interval'][1])
                    else:
                        row.update(delta=np.nan,lower=np.nan,upper=np.nan)
                    summary.append(row)
    save(HERE/'modern.csv',detailed)
    save(HERE/'observed.csv',summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tasks',choices=['measure','history','predict','score','top','independent'],nargs='+')
    args=parser.parse_args()
    HERE.mkdir(exist_ok=True)
    for task in args.tasks:
        if task=='predict':
            predictions()
        elif task=='measure':
            measurement(CubeSphere(217))
        elif task=='history':
            historical()
        elif task=='score':
            metrics()
        else:
            from prior import run
            run(task)
