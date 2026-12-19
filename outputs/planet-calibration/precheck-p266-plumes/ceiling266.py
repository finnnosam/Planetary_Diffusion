"""Upper limits from redistributing positive warm markers at fixed cold loads."""
from functools import lru_cache
from audit266 import Audit,OUT,CODES,CASES,DEGREES,D,W,NORM,np,save,mf,sys,J
from common263 import points

M = mf.alm_m(31)
ORDER = np.r_[D[DEGREES],D[DEGREES&(M>0)]]
LEVEL = np.arange(2,9)
PART = ORDER[:,None]==LEVEL


def vector(a):
    # Real harmonics scaled to unit RMS, so dot products are spatial means.
    y = a*np.sqrt(W)/NORM
    return np.r_[y[DEGREES].real,y[DEGREES&(M>0)].imag]


@lru_cache(None)
def grid(n):
    p,_ = points(n)
    d,m = mf.alm_l(8),mf.alm_m(8)
    columns = []
    for sign,take in [(1,d>=2),(1j,(d>=2)&(m>0))]:
        for j in np.flatnonzero(take):
            v = np.zeros(len(m),complex)
            v[j] = sign*NORM/np.sqrt(2 if m[j] else 1)
            columns.append(mf.synthesis(v,8,p))
    return np.stack(columns,axis=1)


def ceiling(base,kernel,ref,actual,free=False):
    # All geoid changes at each depth are convex combinations of responses
    # to a single concentrated load. Iterate on a coarse grid to get a useful
    # tangent. Only the final continuous-sphere bound is used for rejection.
    norm = ref@ref
    y = grid(24)
    v = actual.copy()
    def score(x):
        return 1-(x-ref)@(x-ref)/norm
    def support(grad,z):
        return kernel@((grad[:,None]*PART).T@z.T)
    for _ in range(64):
        grad = 2*(ref-v)/norm
        s = support(grad,y)
        if free:
            i,j = np.unravel_index(s.argmax(),s.shape)
            trial = base+kernel[i,ORDER-2]*y[j]
        else:
            idx = s.argmax(1)
            trial = base+(kernel[:,ORDER-2]*y[idx]).sum(0)
        change = trial-v
        u = np.clip((change@(ref-v))/max(change@change,1.e-30),0.,1.)
        if u<1.e-12:
            break
        v += u*change
    grad = 2*(ref-v)/norm
    n = 128
    peak = support(grad,grid(n)).max(axis=1)
    # On a great circle the second derivative of a degree l term is bounded
    # by l² times its coefficient norm times sqrt(2l+1) (rotation generator).
    # Every point is within pi/n by a meridian and parallel. At a maximum
    # the linear term vanishes. Include a numerical margin per evaluation.
    amp = np.sqrt((grad**2)@PART)*np.sqrt(2*LEVEL+1.)
    pad = abs(kernel)@(amp*(.5*(np.pi/n)**2*LEVEL**2+1.e-8))
    upper = score(v)+grad@(base-v)+((peak+pad).max() if free else (peak+pad).sum())
    assert upper>=max(score(actual),score(v))-1.e-8
    return min(1.,upper),score(v),pad.max() if free else pad.sum()


def analyze(a,code,case,rows):
    g = a.g
    path, = (OUT/case).glob(code+'-*-open.npz')
    with np.load(path) as f:
        x = f['x'][0]
        hot = g.loads(f['hp'],f['hz'],f['hm'])
        hz,hm = f['hz'],f['hm']
    n = vector(g.k.geoid(x))
    np.testing.assert_allclose(n@n,mf.spectrum(g.k.geoid(x),31)[2:9].sum())
    for region,mask in [('deep',g.z>=1700.e3),('all',g.z>0)]:
        fixed = x+hot*mask[:,None]
        base = vector(g.k.geoid(fixed))
        # Mean areal density times unit-RMS harmonics gives the vector
        # of the load from a single point in that shell.
        mean = hot[mask,0].real/NORM
        k = -g.k.geoid_kernels()[0][2:9,mask].T*mean[:,None]
        proj = vector(g.k.geoid(-hot*mask[:,None]))
        np.testing.assert_allclose(base+proj,n,atol=1.e-7)
        # Check normalization against direct point loading at one grid point.
        p = points(24)[0][11:12]
        concentrated = -mean[:,None]*mf.point_alm(p,np.array([4*np.pi]),31)
        test = np.zeros_like(x)
        test[mask] = concentrated
        np.testing.assert_allclose(vector(g.k.geoid(test)),k[:,ORDER-2].sum(0)*grid(24)[11],atol=1.e-6)
        f = a.flow[mask]
        gain = np.maximum(-f,.5*f)*np.sqrt(5.)/NORM
        fixed_flow = a.flow@fixed[:,J].real
        same = fixed_flow+gain@hot[mask,0].real*NORM
        mass = hm[mask[g.index(hz)]].sum()
        free = fixed_flow+(gain*g.factor[mask]/g.r[mask]**2).max()*mass
        coeff = mass*g.factor[mask]/g.r[mask]**2/(4*np.pi)
        radial = -g.k.geoid_kernels()[0][2:9,mask].T*coeff[:,None]
        assert free>=same-1.e-6 and same>=a.flow@x[:,J].real-1.e-6
        row = dict(code=code,case=case,region=region,flow=a.flow@x[:,J].real,fixed=fixed_flow,
                   angular=same,radial=free)
        for key,ref in a.refs.items():
            row[key],row[key+'_trial'],row[key+'_pad'] = ceiling(base,k,vector(ref),n)
            row[key+'_radial'],row[key+'_reachable'],_ = ceiling(base,radial,vector(ref),n,True)
            assert row[key+'_radial']>=row[key+'_trial']-1.e-7
        rows.append(row)


if __name__=='__main__':
    a = Audit()
    rows = []
    for case in sys.argv[1:] or CASES:
        for code in CODES:
            analyze(a,code,case,rows)
    save(OUT/'ceiling.csv',rows)
