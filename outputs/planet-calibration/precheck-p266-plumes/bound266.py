"""Necessary inventory to reproduce observed deep harmonics with one sign held fixed."""
from itertools import combinations_with_replacement
from functools import lru_cache
from audit266 import OUT,UNIT,Audit,CODES,CASES,DEGREES,save,sys,mf,np,NORM,BANDS,events


@lru_cache(None)
def quadrature(n):
    z,w = np.polynomial.legendre.leggauss(n)
    phi = np.arange(2*n)*np.pi/n
    h = np.sqrt(1-z[:,None]**2)
    p = np.stack(np.broadcast_arrays(h*np.cos(phi),h*np.sin(phi),z[:,None]),axis=-1).reshape(-1,3)
    w = np.repeat(w/(4*n),2*n)
    np.testing.assert_allclose(w.sum(),1.)
    bases = []
    for order in (3,4):
        # Restricted to the sphere, homogeneous monomials of order k span
        # degrees k, k-2, ... . Their products are even and band-limited to 2k.
        v = np.stack([p[:,ids].prod(1) for ids in combinations_with_replacement(range(3),order)],1)
        q,r = np.linalg.qr(np.sqrt(w[:,None])*v)
        assert np.min(abs(r.diagonal()))>1.e-6
        bases.append(q)
    q = np.column_stack(bases)
    return p,bases,q,np.array([q.T@(v[:,None]*q) for v in p.T])


def certificate(matrix,dipoles):
    """Choose a sum of squares with small dipole. Every iterate is a valid bound."""
    size = np.linalg.norm(matrix)
    if not size:
        return 0.
    # Smooth minimum eigenvalue, maximizing over a nuisance degree one.
    # Use the actual witness contraction, never the optimizer's objective.
    def witness(u):
        e,v = np.linalg.eigh(matrix/size+np.einsum('i,ijk->jk',u,dipoles))
        weights = np.exp(-400*(e-e[0]))
        rho = (v*(weights/weights.sum()))@v.T
        d = np.einsum('ij,kij->k',rho,dipoles)
        return d,-(rho*matrix).sum()/(1+3*np.linalg.norm(d))
    u = np.zeros(3)
    best = 0.
    for _ in range(18):
        d,value = witness(u)
        best = max(best,value)
        if np.linalg.norm(d)<1.e-10:
            break
        jac = np.column_stack([(witness(u+e)[0]-witness(u-e)[0])/(2.e-6)
                               for e in 1.e-6*np.eye(3)])
        step = np.linalg.lstsq(jac,d,rcond=1.e-10)[0]
        for scale in .5**np.arange(18):
            if np.linalg.norm(witness(u-scale*step)[0])<np.linalg.norm(d):
                u -= scale*step
                break
        else:
            break
    return best


def minimum(column,n):
    p,bases,q,dipoles = quadrature(n)
    y = mf.synthesis(column*DEGREES,31,p)
    # For any unit mean-square test polynomial P, the integral of H P²
    # is nonnegative. Its only unknown harmonic contribution is mean(H).
    even = max(-np.linalg.eigvalsh(b.T@(y[:,None]*b))[0] for b in bases)
    return max(even,certificate(q.T@(y[:,None]*q),dipoles))


def bound(a,code,case,rows):
    folder = OUT/case
    path, = folder.glob(code+'-*-open.npz')
    with np.load(path) as f:
        x,hm,hp,hz = f['x'][0],f['hm'],f['hp'],f['hz']
        erased = a.g.loads(f['pos'],f['z'],events(code)['mass'][f['ids']]*(1.-f['live']))
    g = a.g
    hot = g.loads(hp,hz,hm)
    cold = x+hot
    supplied = 500*CASES[case].get('power',15.)
    if CASES[case].get('warm'):
        from heat266 import profile
        supplied += profile()[1]/UNIT
    for band in ('deep','base'):
        lo,hi = BANDS[band]
        j = (g.z>=1000*lo)&(g.z<1000*hi)
        # Even a marker at the most effective radius cannot contribute
        # more mean thermal density than this. Ignore core compensation.
        width = (hi-lo)*1000
        efficiency = UNIT*np.max(g.factor[j]/g.r[j]**2)/(4*np.pi*width)
        def col(y):
            return y[j].sum(0)/width
        def lower(y):
            b,c = [minimum(y,n) for n in (12,24)]
            np.testing.assert_allclose(b,c,atol=1.e-7,rtol=0.)
            return c
        mean = col(hot)[0].real/NORM
        available = hm[(hz>=lo*1000)&(hz<hi*1000)].sum()/UNIT
        assert lower(col(hot))<=mean+1.e-7 and mean<=efficiency*available+1.e-7
        actual = col(hot+erased)
        assert lower(actual)<=actual[0].real/NORM+1.e-7
        for key,obs in a.obs.items():
            expected = col(cold-obs)
            required = lower(expected)
            rows.append(dict(code=code,case=case,model=key,band=band,mean=mean,minimum=required,
                need=required/efficiency,available=available,allHeat=hm.sum()/UNIT,supplied=supplied,
                extra=max(0.,required-mean)/efficiency,allNeed=lower(expected+col(erased))/efficiency))


def main(cases):
    a = Audit()
    rows = []
    for case in cases:
        for code in CODES:
            bound(a,code,case,rows)
    save(OUT/'bound.csv',rows)


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
