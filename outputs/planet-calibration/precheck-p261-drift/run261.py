"""Rebuild the actual confirmed local and reconstructed EEE supply records."""
from pathlib import Path
import sys
import time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p260-margins'))
from run260 import OUT as PRIOR
from plates260 import CubeSphere,mf,R,save
from parcels244 import data,RADII,FACTORS
from earth244 import PATHS
from planet_tectonics.mantle import PARAMS
from profiles247 import PROFILES

OUT = PRIOR.parent/'earth-drift-261'
OUT.mkdir(exist_ok=True)


def loads(f):
    return f.record.layer_loads(f.z_cut,len(f.radii),R,f.lmax,factor=f.factor)


def run(code,interface,mode,sub,variant=''):
    key = f'{code}{variant}-{interface}-{mode}-{sub}'
    sub = int(sub)
    d = data(code)
    when = d.get('confirmation',d['burial'])
    g = CubeSphere(217)
    f = mf.MantleFlow(g,dict(PARAMS,slab_transport=mode,mantle_interface=interface))
    r = f.record
    np.testing.assert_array_equal(f.radii,RADII)
    np.testing.assert_array_equal(f.factor,FACTORS)
    start = time.monotonic()
    if variant in PROFILES:
        f.kernels = mf.FlowKernels(R,RADII,*PROFILES[variant],31,interface=interface)
    elif variant in ('heatA','heatB'):
        rng = np.random.default_rng(261 if variant=='heatA' else 262)
        get_velocity = f.interior.velocity
        descend = r._descend
        def time_left(*args):
            nonlocal years
            years = descend(*args)
            return years
        years = None
        def spread(coeff,pos,z,cut):
            u,v = get_velocity(coeff,pos,z,cut)
            idx = np.flatnonzero(r.released & (years>0.))
            t = np.minimum(years[idx],1.e6)
            years[idx] -= t
            # Gaussian displacement of the heat marker in Cartesian space
            # after one exact spherical drift. Convert the result back to
            # the radial increment and great circle used in Interior.advance.
            a = v*(t/(R-z))[:,None]
            angle = np.linalg.norm(a,axis=1)[:,None]
            p = np.cos(angle)*pos+np.sinc(angle/np.pi)*a
            moved = p*(R-z+t*u)[:,None]+rng.normal(size=p.shape)*np.sqrt(2.e-6*t*31557600.)[:,None]
            rad = np.linalg.norm(moved,axis=1)
            p = moved/rad[:,None]
            mu = (p*pos).sum(1)
            h = p-mu[:,None]*pos
            arc = np.arctan2(np.linalg.norm(h,axis=1),mu)
            return (rad-(R-z))/t,h*((R-z)/t/np.sinc(arc/np.pi))[:,None]
        remove = r._take
        def drop(mask):
            nonlocal years
            years = years[mask]
            remove(mask)
        r._take = drop
        r._descend = time_left
        f.interior.velocity = spread
    elif variant in ('vertical','shallow','middle','deep','lower','basal'):
        get_velocity = f.interior.velocity
        def vertical(coeff,pos,z,cut):
            u,v = get_velocity(coeff,pos,z,cut)
            band = dict(vertical=(0.,3000.),shallow=(0.,1000.),middle=(1000.,1700.),deep=(1700.,3000.),
                        lower=(1700.,2500.),basal=(2500.,3000.))
            lo,hi = band[variant]
            v[(z>=lo*1000)&(z<hi*1000)] = 0.
            return u,v
        f.interior.velocity = vertical
    elif variant=='older':
        with np.load(OUT/'older.npz') as old:
            for t in range(500,250,-1):
                f.advance_record(1.)
                if t%5==0:
                    fields = tuple(old[str(t)+k] for k in ('pos','direction','mass','speed'))
                r.deposit(*fields,1.-t)
                r.merge(g,f.z_cut)
                if t%50==0:
                    print(key,t,r.size,round(time.monotonic()-start,1),flush=True)
    elif variant=='unmerged':
        # Save the row of each survivor in the original birth archive.
        active = np.empty(0,np.int64)
        take_rows = r._take
        def subset(mask):
            nonlocal active
            active = active[mask]
            take_rows(mask)
        r._take = subset
    else:
        assert variant==''
    prior = r.deposited_kg
    rows,fields = [],[]
    for t in range(249,-1,-1):
        for i in range(sub):
            f.advance_record(1./sub,arrival=-t-1+(i+1)/sub)
        take = when==t
        if variant=='unmerged':
            active = np.r_[active,np.flatnonzero(take)]
        else:
            r.merge(g,f.z_cut)
        f.record.deposit(d['pos'][take],d['direction'][take],d['mass'][take],d['speed'][take],-d['burial'][take])
        err = abs(r.total_mass()+r.exited_kg-r.deposited_kg)/max(1.,r.deposited_kg)
        assert err<1.e-10
        if t%5==0:
            x = loads(f)
            fields.append(x)
            assert np.isfinite(x).all()
            assert np.max(abs(np.linalg.norm(r.pos,axis=1)-1.))<1.e-9
            deep = (r.z>=1700.e3)&(r.z<2500.e3)
            returned = ((r.z<660.e3)&r.released) if r.released is not None else np.zeros(r.size,bool)
            rows.append(dict(age=t,count=r.size,supply=r.deposited_kg,exit=r.exited_kg,
                             mass=r.total_mass(),deep=r.mass[deep].sum(),returned=r.mass[returned].sum(),
                             error=err,elapsed=time.monotonic()-start))
        if t%25==0:
            print(key,t,r.size,round(time.monotonic()-start,1),flush=True)
    np.testing.assert_allclose(r.deposited_kg,d['mass'].sum()+prior,rtol=1.e-11)
    if code=='local' and mode=='kinematic':
        with np.load(PATHS[code]/'loads.npz') as ref:
            print('relative load difference',np.linalg.norm(x-ref['loads'])/np.linalg.norm(x))
    save(OUT/(key+'.csv'),rows)
    if variant=='unmerged':
        np.testing.assert_array_equal(d['mass'][active],r.mass)
        np.save(OUT/(key+'.npy'),active)
    np.savez(OUT/(key+'.npz'),x=np.stack(fields[::-1]),pos=r.pos,z=r.z,mass=r.mass,born=r.born)


if __name__=='__main__':
    run(*sys.argv[1:])
