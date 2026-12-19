"""Tangential poloidal and toroidal velocities in the dated mantle frame."""
import numpy as np
import ducc0
from run258 import OUT,R,save
from flow245 import mf
from earth244 import ROOT,forced,CubeSphere
from boundary244 import motion

D = mf.alm_l(31)
UNIT = 1.e3*31557600


def project(g,v):
    loc = mf.fields.node_loc(g.xyz)
    a = np.array([(v*b).sum(1) for b in mf._tangent_basis(loc)])
    x = ducc0.sht.experimental.adjoint_synthesis_general(
        map=a*(g.area/R**2),spin=1,lmax=31,loc=loc,epsilon=1.e-10,nthreads=1)
    return x/np.sqrt(np.maximum(1,D*(D+1)))


def check(g):
    rng = np.random.default_rng(258)
    for k in range(2):
        coeff = np.zeros((2,len(D)),complex)
        coeff[k] = rng.normal(size=len(D))*(D>0)/(1+D)**2
        v = mf.gradient(coeff[k],31,g.xyz)
        proj = project(g,np.cross(g.xyz,v) if k else v)
        error = np.linalg.norm(proj-coeff)/np.linalg.norm(coeff)
        print('projection',k,error,flush=True)
        assert error<.001


def main():
    g = CubeSphere(217)
    check(g)
    from scripts.earth_stages import field
    derived = OUT/'stages'
    derived.mkdir(exist_ok=True)
    series = np.zeros((251,2,len(D)),complex)
    log = []
    for t in range(1,251):
        folder = ROOT/'stages' if t<=240 else derived
        if t>240 and not (folder/f'{t:03d}.npz').exists():
            field((folder,t))
        labels,rot,stats = forced.load_stage(folder,t,g)
        ids = sorted(rot)
        omega = np.array([rot[i] for i in ids])[np.searchsorted(ids,labels)]
        v = np.cross(omega,g.xyz)*R/1000
        with np.load(folder/f'{t:03}.npz') as f:
            take = np.isfinite(f['velocity']).all(1)
            v[f['network'][take]] = f['velocity'][take]
        a = project(g,v)
        series[t] = a/UNIT
        if t==1:
            np.testing.assert_allclose(series[t,0],motion()['stage'],rtol=1.e-9,atol=1.e-20)
        def rms(v):
            return np.sqrt(mf.gradient_power(v,31))
        log.append(dict(t=t,network=stats['network_pct'],missing=stats['missing_pct'],
                        speed=np.sqrt(np.average((v*v).sum(1),weights=g.area)),
                        poloidal=rms(a[0]),toroidal=rms(a[1]),spin=rms(a[1]*(D==1))))
        if t%50==0:
            print(t,log[-1],flush=True)
    assert np.isfinite(series).all()
    np.save(OUT/'vel.npy',series)
    save(OUT/'motion.csv',log)


if __name__=='__main__':
    main()
