"""Test what the initial cover inherited from the imposed field, before any future evolution."""
import argparse
from contextlib import ExitStack
import json
from unittest.mock import patch
import numpy as np

from planet_tectonics import start as init
from planet_tectonics import mantle_flow as mf
from planet_tectonics.params import EARTH_STABLE_SED_BARE
from scripts import historical_start as hs
from scripts import earth_mantle as em
from scripts.earth_history import read_earth
from scripts.earth_relief import infer,install
from scripts.earth_event_atlas import save
from scripts.earth_windows import ROOT,digest,water
from response import PRIOR,SINK,ref


def setup(mode,history=ROOT/'initial.npz'):
    inherit=em.inherit
    observed={}
    direct=mode=='response'
    def early(m,path):
        inherit(m,path)
        m.unplaced=None
        m.measured=None
        if direct:
            # Independent calculation from the inherited loads, only at this initial state.
            f=m.flow
            r=f.record
            x=r.layer_loads(f.z_cut,len(f.radii),f.g.radius,f.lmax,f.nthreads,f.factor)
            h,v=f.kernels.surface(x)
            np.testing.assert_allclose(f.V,v*3.15576e7)
            f.scale=ref()[-1]
            f.H=h/f.rho_m*f.scale[mf.alm_l(f.lmax)]
            f.h_air=mf._synthesis(f.H,f.lmax,f._loc,f.nthreads)
    def measured(crust,area,xyz,c,rng,p,bare):
        x,y=(init._nscore(v,area) for v in [crust,bare])
        r=init._wcorr(x,y,area)
        u,v=EARTH_STABLE_SED_BARE
        s=(u*u+v*v-2*r*u*v)/(1-r*r)
        observed.update(r=r,R2=s)
        if not np.isfinite(s) or abs(r)>=1. or s>=.99:
            raise ValueError(f'Ill-conditioned cover regression: {observed}')
        return init.start_sediment(crust,area,xyz,c,rng,p,bare=bare)
    with ExitStack() as stack:
        stack.enter_context(patch.object(hs,'start_sediment',measured))
        # Reconstruct the *original* interpolation, including cos(pi/2)
        # mixing a trace of the preceding map at an exact knot. For the
        # no-background starts no residual clock is consulted.
        params={'residual_time':'ease'} if mode in ('inherited','slabs') else {}
        if mode in ('early','response'):
            stack.enter_context(patch.object(em,'inherit',early))
        s,meta=hs.historical(history,0,params,sim_class=hs.Driven,slabs=PRIOR,slabs_only=mode=='slabs')
    return s,meta,observed


def build(mode):
    s,meta,obs=setup(mode)
    g,flow=s.g,s.mantle.flow
    rates=s.world['cont']
    def rms(x):
        return np.sqrt(np.average(x*x,weights=g.area))
    if mode=='response' or mode=='early':
        assert s.mantle.measured is None and s.mantle.unplaced is None
    np.testing.assert_allclose(flow.record.total_mass()+flow.record.exited_kg,flow.record.deposited_kg,rtol=1.e-11)
    np.testing.assert_allclose(s.dyn,s.mantle.air(-250)+s.mantle.swells(-250),atol=1.e-10)
    if mode!='inherited':
        np.testing.assert_allclose(s.mantle.air(-250),flow.h_air,atol=1.e-10)
    pre={k:s.world[k].copy() for k in ['sed','thick','therm','cont','born']}
    pre.update(air=flow.h_air,external=s.mantle.air(-250)-flow.h_air,
               swell=s.mantle.swells(-250),velocity=flow.placed_velocity(),raw=flow.raw_power,mass=flow.record.mass)
    print(mode,'cover',obs,'RMS',rms(flow.h_air),rms(pre['external']),flush=True)
    thick,fit=infer(s,read_earth(250),spatial=True)
    install(s,thick,fit['sea_m'])
    state=s.state()
    water(s)
    d=SINK/'initial'
    d.mkdir(exist_ok=True,parents=True)
    if mode in ('inherited','slabs'):
        control=ROOT.parent/'earth-support-174'/mode
        old=json.loads((control/'initial.json').read_text())['fit']
        for key,x in old.items():
            np.testing.assert_allclose(fit[key],x,atol=1.e-6,rtol=1.e-8)
        with np.load(control/'250.npz') as data:
            for key in set(state)&set(data.files):
                np.testing.assert_array_equal(state[key],data[key],err_msg=key)
    if mode!='inherited':
        with np.load(d/'inherited.npz') as a:
            for key in ('thick','therm','cont','born','raw','mass','swell'):
                np.testing.assert_array_equal(pre[key],a[key],err_msg=key)
            if mode!='response':
                for key in ('air','velocity'):
                    np.testing.assert_array_equal(pre[key],a[key],err_msg=key)
            if mode=='slabs':
                np.testing.assert_array_equal(pre['sed'],a['sed'])
            obs.update(cover_delta_m=np.average(abs(pre['sed']-a['sed'])[rates],weights=g.area[rates]),
                       inverted_delta_m=np.average(abs(thick-a['inferred'])[rates],weights=g.area[rates]))
    np.savez_compressed(d/f'{mode}.npz',**pre,inferred=thick,fit=json.dumps(fit),hash=digest(state))
    print(mode,'fitted',fit['rms_m'],fit['volume_change_pct'],obs,flush=True)
    return dict(mode=mode,**obs,**fit,placed=rms(flow.h_air),external=rms(pre['external']),mass=flow.record.total_mass())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('modes',nargs='+',choices=['inherited','slabs','early','response'])
    a=p.parse_args()
    rows=[]
    for mode in a.modes:
        row=build(mode)
        rows.append(dict(cover_delta_m=0.,inverted_delta_m=0.)|row)
    save(SINK/('starts-'+a.modes[0]+'.csv'),rows)
