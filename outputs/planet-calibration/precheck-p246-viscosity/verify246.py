"""Check load-to-flow transfer and symmetry before interpreting the histories."""
from time import perf_counter
import numpy as np
from weak246 import OUT, Solver, PARTIAL, R, L, mf, reference, save
from flow245 import potential, B


def verify(limit=8,n=16,refine=1):
    faces = np.r_[np.linspace(R-300e3,R-2850e3,52),B,R,mf.CMB_RADIUS_M]
    v = Solver(faces,limit,n,refine)
    x = reference('continuity')
    i = L<=limit
    h,u = PARTIAL.surface(x)
    li = v.degree
    p = potential(faces,limit)[:,li]
    exact = dict(h=h[i]/3300,v=u[i],n=PARTIAL.geoid(x)[i],
                 s=(PARTIAL.interface_load[li].T*x[:,i]).sum(0),core=(PARTIAL.KC[li].T*x[:,i]).sum(0),
                 f=np.einsum('ijk,kj->ij',p,np.vstack((x[:,i],(PARTIAL.interface_load[li].T*x[:,i]).sum(0)))))
    y = v.solve(x[:,i],None)
    norms = {k:np.linalg.norm(y[k]-a)/np.linalg.norm(a) for k,a in exact.items()}
    print('Radial error',refine,norms,flush=True)
    np.testing.assert_allclose(v.modes.complex(v.modes.real(x[:,i]))[:,1:],x[:,i][:,1:])
    rng = np.random.default_rng(246)
    a,b = rng.normal(size=(2,v.ndof,len(v.modes.l)))
    w = rng.random((len(v.depth),2*n*n))*np.pi**2/n**2
    w2 = np.tile(w,(1,2))
    def op(x):
        return v.perturb(x,(w,w2,w2))[:-2]
    aa,bb = op(a),op(b)
    assert (a*aa).sum()>0 and (b*bb).sum()>0
    np.testing.assert_allclose((a*bb).sum(),(b*aa).sum(),atol=1.e-10)
    # Scaling the whole radial rheology including the interface leaves the stress invariant.
    from budget232 import ETA
    scaled = mf.FlowKernels(R,PARTIAL.r,ETA[0],ETA[1]*2,limit,interface='partial')
    sh,sv = scaled.surface(x[:,i])
    np.testing.assert_allclose(sh,h[i],rtol=1.e-7,atol=1.e-5)
    np.testing.assert_allclose(2*sv,u[i],rtol=1.e-7,atol=1.e-19)
    d = rng.random((len(v.depth),n,2*n))
    now = perf_counter()
    r = v.solve(x[:,i],d)
    print('CG',round(perf_counter()-now,4),r['iterations'],r['residual'],r['power']/y['power'])
    assert 0<r['power']<y['power']
    return dict(refine=refine,limit=limit,rings=n,**norms)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    rows = [verify(refine=j) for j in (1,2)]
    save(OUT/'verification.csv',rows)
    assert max(rows[0]['n'],rows[0]['h'])<.001
