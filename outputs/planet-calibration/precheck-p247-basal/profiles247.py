"""Common Earth reference and viscosity profiles. Heights and geoid are in metres."""
import sys
from pathlib import Path
from functools import lru_cache
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p245-mantle'))
from flow245 import (R, B, RADII, L, mf, earth, metrics, compare_depth, save, rms, prod, OUT as OLD)
from limits244 import PROFILES as P, pair, OBS

OUT = OLD.parent/'earth-basal-247'
OUT.mkdir(exist_ok=True)
PROFILES = dict(P)
base,eta = P['sh08']
v = eta.copy()
v[:np.argmax(v)] = v.max()
PROFILES['plateau'] = (base,v)
MODELS = ('smean2','s40rts')
SOURCES = ('continuity','local','earth')


@lru_cache(None)
def kernels(profile,r=tuple(RADII)):
    if profile in P:
        return pair(r,profile)
    return tuple(mf.FlowKernels(R,r,*PROFILES[profile],31,interface=i) for i in ('open','partial'))


def response(k,x):
    return np.stack([k.geoid(x),k.surface(x)[0]/3300,(k.interface_load[L].T*x).sum(0)])


@lru_cache(None)
def observed(model):
    loads = []
    for fast in (False,True):
        _,ls = earth.density_loads(model,fast,300.)
        z = np.array([h for h,_ in ls])
        loads.append(np.stack([a for _,a in ls]))
    full,fast = loads
    return z,fast,full-fast


@lru_cache(None)
def seismic(profile,model):
    z,fast,slow = observed(model)
    k = kernels(profile,tuple(R-z*1e3))[1]
    def part(x,lo,hi=3000):
        return response(k,x*((z>=lo)&(z<hi))[:,None])
    return dict(signed=part(fast+slow,300),fast=part(fast,300),slow=part(slow,300),
                lower=part(slow,660),deep=part(slow,1700),base=part(slow,2500))


def region(west,east,south,north):
    p,t = np.meshgrid(np.deg2rad(np.arange(west,east)+.5),np.deg2rad(np.arange(south,north)+.5))
    xyz = np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=-1).reshape(-1,3)
    w = np.cos(t).ravel()
    return mf.point_alm(xyz,w/w.sum(),31)*np.where(mf.alm_m(31)>0,2.,1.)*((L>=2)&(L<=8))


PAC = region(120,170,-25,15)
IND = region(50,100,-30,10)


def places(n):
    return dict(pacific=np.vdot(PAC,n).real,indian=np.vdot(IND,n).real)


def score(a):
    n,h,s = a
    return dict(**metrics(n,h),**compare_depth(s)[0],**places(n))


if __name__=='__main__':
    rows = []
    for profile in PROFILES:
        for model in MODELS:
            s = seismic(profile,model)
            np.testing.assert_allclose(s['signed'],s['fast']+s['slow'],atol=1.e-7)
            for name,a in s.items():
                rows.append(dict(profile=profile,model=model,load=name,**score(a)))
    save(OUT/'tomography.csv',rows)
    save(OUT/'observed.csv',[dict(name=name,rms=rms(o),**places(o)) for name,o in OBS.items()])
