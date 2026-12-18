"""Poloidal response of the same radial mantle under a specified surface velocity."""
from functools import lru_cache
from itertools import islice
import ducc0
import numpy as np
from earth244 import OUT, ROOT, forced, fields, mf, CubeSphere, kernels, metrics, R, L, rms, save
from budget244 import available, OBS, transition
from budget232 import sources, B, prod


def poloidal(g,velocity):
    # Adjoint of mf.gradient, divided by the harmonic gradient norm.
    loc = mf.fields.node_loc(g.xyz)
    tangent = np.array([(velocity*v).sum(1) for v in mf._tangent_basis(loc)])
    alm = ducc0.sht.experimental.adjoint_synthesis_general(
        map=tangent*(g.area/R**2),spin=1,lmax=31,loc=loc,epsilon=1.e-10,nthreads=1)[0]
    return alm/np.sqrt(np.maximum(1,L*(L+1)))


def motion():
    g = CubeSphere(217)
    folder = ROOT/'stages'
    labels,rot,_ = forced.load_stage(folder,1,g)
    ids = sorted(rot)
    omega = np.array([rot[i] for i in ids])[np.searchsorted(ids,labels)]
    v = np.cross(omega,g.xyz)*R/1000  # km/Myr or mm/yr
    rigid = poloidal(g,v)
    with np.load(folder/'001.npz') as f:
        take = np.isfinite(f['velocity']).all(1)
        v[f['network'][take]] = f['velocity'][take]
    stage = poloidal(g,v)
    # Check normalization and sign on a band-limited velocity, then check adjoint on actual velocities.
    test = np.where((L>=2)&(L<=8),stage,0.)
    u = mf.gradient(test,31,g.xyz)
    np.testing.assert_allclose(prod(test*L*(L+1),stage),np.average((v*u).sum(1),weights=g.area),rtol=1.e-8)
    error = rms(poloidal(g,u)-test)/rms(test)
    print('vector projection relative RMS error',error)
    assert error<.001
    return {'fixed':stage*0,'stage':stage/(1.e3*31557600),'rigid':rigid/(1.e3*31557600)}


@lru_cache(None)
def response(radii,partial):
    """Solve for core velocity, core stress, transition mass given top [u_r, u_h].
    Keep the pressure/velocity relation at 660 identical to the original flow.
    For free slip, S=-2/3 u_open/u_sheet = -2 u_partial/u_sheet.
    """
    k = kernels(radii)[int(partial)]
    out = np.zeros((32,3,len(radii)+1))
    for l in range(1,32):
        dec = []
        for et in k.eta:
            w,v = np.linalg.eig(mf.system_matrix(l,et/mf.ETA0))
            dec.append((w.real,v.real,np.linalg.inv(v.real)))
        top = k._between(dec,R,k.c)[:,[1,2]]
        mid = k._between(dec,B,k.c)[0,[1,2]]
        def jump(r):
            return k._between(dec,R,r)[:,2]*r*mf.G/mf.ETA0
        sheet = jump(B)
        free = np.linalg.solve(top[[0,3]],-sheet[[0,3]])
        admittance = mid@free
        assert admittance<0.
        # First two rows require the imposed velocities. The last imposes the sheet law.
        a = np.column_stack((top,sheet))
        mat = np.vstack((a[:2],np.r_[2*mid,admittance] if partial else [0.,0.,1.]))
        load = np.stack([jump(r) for r in radii],axis=1)
        source = np.array([k._between(dec,B,r)[0,2]*r*mf.G/mf.ETA0 if r<B else 0. for r in radii])
        rhs = np.vstack((-load[:2],-2*source if partial else 0*source))
        y = np.linalg.solve(mat,np.column_stack((rhs,[0.,1.,0.])))
        stress = a[2]@y+np.r_[load[2],0.]
        out[l] = [-stress*mf.ETA0/R/mf.G,y[1]*mf.ETA0/k.c/mf.G,y[2]]
        # Independently reproduce the original unit responses with the free velocities.
        test = out[l,:,:-1]+out[l,:,-1:]*k.KV[l]
        expected = np.array([k.KH[l],k.KC[l],k.interface_load[l] if partial else k.KH[l]*0])
        # Degree 31 just above the CMB involves cancellation of large propagator terms.
        err = np.max(abs(test-expected))
        if err>1.e-6:
            print('unit discrepancy',len(radii),partial,l,err)
        assert err<(1.e-9 if l<=8 else 1.e-4)
    return out


def imposed(r,x,partial,v):
    k = kernels(tuple(r))[int(partial)]
    kernels_v = response(tuple(r),partial)
    h,c,s = np.einsum('imj,ji->mi',kernels_v[L],np.vstack((x,v)))
    scale = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*L+1))*(L>0)
    n = scale*((x*(r[:,None]/R)**(L+2)).sum(0)+h+c*(k.c/R)**(L+2)+s*(B/R)**(L+2))
    return n,h/3300,s


def main():
    motions = motion()
    rows = []
    for name,r,x in [*available(),*islice(sources(),2)]:
        for partial in (False,True):
            k = kernels(tuple(r))[int(partial)]
            free,hf,sf,_ = fields(k,x)
            hf = hf.sum(0)
            test = imposed(r,x,partial,k.surface(x)[1])
            for a,b in zip((free,hf,sf),test):
                assert rms(a-b,1,31)<max(.0001,rms(a,1,31)*1.e-5)
            fixed = imposed(r,x,partial,motions['fixed'])
            for tag,v in motions.items():
                n,h,s = imposed(r,x,partial,v)
                if tag=='stage':
                    nv,hv,sv = imposed(r,x*0,partial,v)
                    for a,b,c in zip((n,h,s),fixed,(nv,hv,sv)):
                        np.testing.assert_allclose(a,b+c,atol=.0001)
                row = dict(run=name,partial=partial,boundary=tag,**metrics(n,h),**transition(s),
                           change=rms(n-free),load_m=rms(fixed[0]),motion_m=rms(n-fixed[0]),
                           load_h=rms(fixed[1],1,31),motion_h=rms(h-fixed[1],1,31))
                for l in (2,4):
                    o = OBS['chambat']
                    row[f'delta{l}'] = prod(n-free,2*o-n-free,l,l)/prod(o,o)
                rows.append(row)
                if tag!='rigid':
                    print(name,partial,tag,np.round([row[i] for i in ('chambat_VR','nakiboglu_VR','rms',
                                                 'ocean_correlation','cap_km','motion_m')],3))
    save(OUT/'boundary.csv',rows)


if __name__=='__main__':
    main()
