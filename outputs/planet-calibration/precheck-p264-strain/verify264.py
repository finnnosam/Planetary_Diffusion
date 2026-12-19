"""Independent radial propagation, power, reciprocity and angular strain checks."""
from strain264 import np,ducc0,Grid,Solver,SPEED,YEAR,mf,R
from pulse264 import path,OUT,save,J,FACTOR,W
from planet_tectonics.slab_transport import Interior
from profiles247 import PROFILES


def relative(a,b):
    return np.linalg.norm(a-b)/np.linalg.norm(b)


def spin_test(s):
    # Covariant derivatives of E and B velocity harmonics at the Gauss nodes.
    rng = np.random.default_rng(264)
    n = s.n
    lat = np.arccos(np.polynomial.legendre.leggauss(n)[0][::-1])
    theta,phi = np.meshgrid(lat,np.arange(2*n)*np.pi/n,indexing='ij')
    loc = np.column_stack((theta.ravel(),phi.ravel()))
    u = rng.normal(size=(2,len(s.m.l)))
    a = s.m.complex(u)
    def flow(points):
        return ducc0.sht.experimental.synthesis_general(alm=a,spin=1,lmax=s.limit,loc=points,
                                                        epsilon=1.e-11,nthreads=1)
    raw = flow(loc)
    np.testing.assert_allclose(raw.ravel(),u.ravel()@s.angular[1],atol=1.e-7)
    h = 1.e-5
    dt,dp = [(flow(loc+h*b)-flow(loc-h*b))/(2*h) for b in np.eye(2)]
    cot = 1/np.tan(loc[:,0])
    dp /= np.sin(loc[:,0])
    strain = np.array([dt[0]-dp[1]-cot*raw[0],dt[1]+dp[0]-cot*raw[1]])
    scale = np.sqrt(s.m.l*(s.m.l+1)-2)
    # A common sign convention for both spin-2 channels cancels in work.
    y = (u*scale).ravel()@s.angular[2]
    assert min(relative(y,strain.ravel()),relative(-y,strain.ravel()))<1.e-6


def compare(s,k,x,factor):
    q = s.solve(x,np.full((len(s.depth),2*s.n**2),factor-1.),1.e-10)
    v = Interior(k).coefficients(x)[:,:,s.low]
    h = k.surface(x)[0][s.low]/3300
    a = k.geoid(x)[s.low]
    core = (k.KC[s.l].T*x[:,s.low]).sum(0)
    assert np.linalg.norm(q['velocity'][:,2])<1.e-8*np.linalg.norm(v)
    return dict(geoid=relative(q['geoid'],a),relief=relative(q['h'],h),
                core=relative(q['core'],core),radial=relative(q['velocity'][:,0],v[:,0]),
                tangent=relative(q['velocity'][:,1],v[:,1]))


def main():
    g = Grid()
    base,eta = PROFILES['sh08']
    aug = np.unique(np.r_[base,1.-660.e3/R])
    v = eta[np.searchsorted(base,aug,side='right')-1]
    v[aug<1.-660.e3/R] *= 2.
    k = mf.FlowKernels(R,g.r,aug,v,31)
    rows = []
    data = []
    for code in ('local','earth'):
        with np.load(path(code)) as f:
            data.extend([(code,i*5,f['x'][i]) for i in (0,20)])
    for limit,n,refine in [(8,16,1),(8,16,2),(8,24,2),(8,32,2),(12,24,2)]:
        s = Solver(g,limit,n,refine)
        spin_test(s)
        for code,age,x in data:
            meta = dict(code=code,age=age,limit=limit,n=n,refine=refine)
            a = compare(s,g.k,x,1)
            b = compare(s,k,x,2)
            assert max([*a.values(),*b.values()])<.001
            delta,t = s.viscosity(x)
            q = s.solve(x,delta,1.e-8)
            y = data[0 if age else 1][-1]
            other = s.solve(y,delta,1.e-8)
            left = (q['u']*s.rhs(y)[:-2]).sum()
            right = (other['u']*s.rhs(x)[:-2]).sum()
            reciprocity = abs(left-right)/np.sqrt(q['work']*other['work'])
            work = -((q['velocity'][:,0]*x[:,s.low].conj()).real*W[s.low]*(g.r[:,None]/R)**2).sum()/(YEAR*SPEED)
            np.testing.assert_allclose(q['work'],work,rtol=1.e-8)
            assert reciprocity<1.e-5 and 0.<q['toroid']<1.
            # Horizontal potential at the two shells bracketing 2700 km.
            flow = FACTOR*q['velocity'][47:49,1,J].real.mean()
            rows.append(dict(**meta,**a,double=max(b.values()),reciprocity=reciprocity,defect=q['defect'],
                             peak=t.max(),work=work,toroid=q['toroid'],flow=flow,
                             zonal=q['geoid'][J].real/np.sqrt(4*np.pi)))
        print(limit,n,refine,max(max(r[k] for k in [*a,'double']) for r in rows[-4:]),
              [round(r['flow'],3) for r in rows[-4:]],flush=True)
    save(OUT/'checks.csv',rows)


if __name__=='__main__':
    main()
