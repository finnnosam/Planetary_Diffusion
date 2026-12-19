"""Independent velocity, work and material volume checks on prescribed flows."""
from area267 import OUT,LAST,np,R,C,CUT,LIMIT,Grid,CODES,W,mf
from stream267 import Stream,volume,L
from pulse264 import save
from smooth267 import Smooth


def jacobian(g,x,pos,dt,eps=1.):
    samples = pos[:,None,None,:]+eps*np.array([-1.,1.])[None,:,None,None]*np.eye(3)[None,None,:,:]
    a = samples.reshape(-1,3)
    r = np.linalg.norm(a,axis=1)
    p,z = g.advect(x,a/r[:,None],R-r,np.full(len(r),dt))
    moved = (p*(R-z)[:,None]).reshape(samples.shape)
    return np.linalg.det((moved[:,1]-moved[:,0])/(2*eps))


def work(g,x,p,z,m):
    test = g.loads(p,z,m)
    c = g.op.coefficients(x)
    u,_ = g.velocity(g.coefficients(x),p,volume(R-z))
    actual = m@(u*mf.thermo_ratio(z/1000)/(R-z)**2)
    power = ((test*c[:,0].conj()).real*W*g.r[:,None]**2).sum()
    err = abs(actual-power)/max(1.,abs(actual))
    assert err<1.e-8
    return err


def main():
    rng = np.random.default_rng(267)
    n = 8192
    p = rng.normal(size=(n,3))
    p /= np.linalg.norm(p,axis=1)[:,None]
    r = np.cbrt(rng.uniform((C+6.e3)**3,(R-350.e3)**3,n))
    positions = p*r[:,None]
    grids = {'bins':Grid(),'stream':Stream(paired=True),'midpoint':Stream(paired=True,midpoint=True)}
    grids['smooth'] = Smooth()
    # Force the work test to include both boundaries.
    z = np.r_[R-r[:-200],np.linspace(CUT,CUT+25.e3,100),np.linspace(LIMIT-5000.,LIMIT,100)]
    mass = rng.uniform(.1,1.,n)
    rows = []
    for code in CODES:
        with np.load(next((LAST/'control').glob(code+'-*-open.npz'))) as f:
            series = f['x']
        for age in (250,100,0):
            x = series[age//5]
            grid = grids['stream']
            f,tangent = grid.coefficients(x)
            defect = -np.diff(f,axis=0)-grid.ds[:,None]*L*tangent
            residual = abs(defect).max()/abs(f).max()
            assert residual<1.e-12 and np.max(abs(f[-1]))==0.
            err = work(grid,x,p,z,mass)
            err = max(err,work(grids['smooth'],x,p,z,mass))
            # Within a nearest-shell cell radial velocity has no derivative.
            # At each shared face the radial velocity itself jumps.
            c = grid.op.coefficients(x)
            jump = np.sqrt((abs(np.diff(c[:,0],axis=0))**2@W)/(4*np.pi))*1.e3
            for key,g in grids.items():
                for dt in (1.,.5):
                    det = jacobian(g,x,positions,dt)
                    d = abs(det-1.)
                    assert np.isfinite(d).all()
                    rows.append(dict(code=code,age=age,scheme=key,dt=dt,rms=np.mean(d*d)**.5,
                                median=np.median(d),p95=np.quantile(d,.95),p99=np.quantile(d,.99),
                                peak=d.max(),folds=(det<=0).sum(),work=err,div=residual,
                                maxJump=jump.max(),rmsJump=np.mean(jump**2)**.5))
            print(code,age,flush=True)
    save(OUT/'jacobian.csv',rows)


if __name__=='__main__':
    main()
