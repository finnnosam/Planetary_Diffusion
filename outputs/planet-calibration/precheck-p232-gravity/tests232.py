"""Independent tests of the location and size of the 660 km mass anomaly."""
import numpy as np

from budget232 import (mf, ETA, R, B, OUT, L, LMAX, kernels, sources, sites, cap_filter,
                       prod, rms, geoids, metrics, compare_depth, save)


def intervals(n,h,dn,dh):
    # n + b dn, h + b dh for a fractional blockage b in [0,1].
    def quadratic(x,y,lo=2,hi=8):
        return np.array([prod(y,y,lo,hi),2*prod(x,y,lo,hi),prod(x,x,lo,hi)])
    def ceiling(p,t):
        return p-np.array([0,0,t])
    def feasible(*qs):
        pts = [0.,1.]
        for q in qs:
            pts.extend(v.real for v in np.roots(q) if v.imag==0 and 0<v.real<1)
        pts = sorted(set(pts))
        def ok(v):
            return all(np.polyval(q,v)<=1e-10*max(abs(q)) for q in qs)
        ranges = [(a,b) for a,b in zip(pts,pts[1:]) if ok((a+b)/2)]
        ranges += [(v,v) for v in pts if ok(v) and not any(a<=v<=b for a,b in ranges)]
        return ' / '.join(f'{a:.5f} to {b:.5f}' for a,b in ranges) or 'none'
    gravity = {key:ceiling(quadratic(n-o,dn),.5*prod(o,o)) for key,o in geoids()}
    res = {k:feasible(q) for k,q in gravity.items()}
    res['both'] = feasible(*gravity.values())
    for hi in (31,3):
        p = quadratic(h,dh,1,hi)
        terrain = [ceiling(p,300**2),-ceiling(p,150**2)]
        res[f'relief{hi}'] = feasible(*terrain)
        res[f'joint{hi}'] = feasible(*terrain,*gravity.values())
    return res


def observed():
    xyz,z = sites()
    filt = cap_filter(10)
    m = mf.alm_m(LMAX)
    Y = np.stack([mf.point_alm(x[None],np.ones(1),LMAX) for x in xyz])
    # Real synthesis has a factor of two for positive orders.
    A = Y*filt*np.where(m==0,1.,2.)
    results, sheets = [],{}
    for limit in (6,8,10):
        re = L<=limit
        im = re & (m!=0)
        M = np.column_stack([A[:,re].real,A[:,im].imag])
        q,r = np.linalg.qr(M,mode='reduced')
        b = np.linalg.solve(r,q.T@z)
        y = M@b
        loo = z-(z-y)/(1-(q*q).sum(1))
        coef = np.zeros(len(L),complex)
        coef[re] = b[:re.sum()]
        coef[im] += 1j*b[re.sum():]
        np.testing.assert_allclose(mf.synthesis(coef*filt,LMAX,xyz),y,rtol=0.,atol=1.e-6)
        coef[0] = 0.
        sheets[limit] = -212.e3*coef
        results.append(dict(limit=limit,condition=np.linalg.cond(r),std_km=y.std(),
                            loo_error_km=np.sqrt(np.mean((z-loo)**2)),loo_corr=np.corrcoef(z,loo)[0,1]))
    save(OUT/'resolution.csv',results)
    return sheets


def local(r,x,slope):
    dt = 0.
    for z,f in [(625,.3),(675,.7)]:
        j, = np.flatnonzero(np.isclose(R-r,z*1e3))
        alpha = mf.ALPHA_GDH1*mf.alpha_ratio(float(z))
        dt -= f*x[j]/(mf.LAYER_M*4000*alpha)
    dt[0] = 0.
    return -212.*slope*1e6*dt/(4000*mf.G)


def main():
    sheets = observed()
    reaction = mf.FlowKernels(R,[B],*ETA,LMAX)
    feasible,results = [],[]
    for name,r,x in sources():
        open_k,part = kernels(tuple(r))
        n = open_k.geoid(x)
        h = open_k.surface(x)[0]/3300.
        s = (part.interface_load[L].T*x).sum(0)
        dn = reaction.geoid(s[None])
        dh = reaction.surface(s[None])[0]/3300.
        np.testing.assert_allclose(n+dn,part.geoid(x),atol=1.e-8)
        np.testing.assert_allclose(h+dh,part.surface(x)[0]/3300.,atol=1.e-8)
        feasible.append(dict(source=name,**intervals(n,h,1.5*dn,1.5*dh)))
        cases = {'partial':s,**{f'depth{l}':v for l,v in sheets.items()},
                 'ambient':local(r,x,-1.7),'mean slope':local(r,x,-.85)}
        for case,sheet in cases.items():
            dg = reaction.geoid(sheet[None])
            dr = reaction.surface(sheet[None])[0]/3300.
            stats,_ = compare_depth(sheet)
            results.append(dict(source=name,case=case,**metrics(n+dg,h+dr),
                                **stats,sheet28_m=rms(dg),relief28_m=rms(dr)))
    save(OUT/'feasible.csv',feasible)
    save(OUT/'alternatives.csv',results)


if __name__ == '__main__':
    main()
