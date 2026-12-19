"""Mechanical response with a radial reference density proportional to r**(-b)."""
from base269 import np,mf,Smooth,R,OUT,sys,CODES,supply
from wall262 import C
from stream267 import turn
from run262 import run

LOW = np.log(mf.prem_lower_mantle_density(2891)/mf.prem_lower_mantle_density(670))/np.log((R-670.e3)/C)
FULL = np.log(5560./3380.)/np.log(R/C)
PROFILES = dict(uniform=0.,lower=LOW,whole=FULL)


def matrix(l,e,b):
    # U,V, S=r*sigma_rr/eta0, T=r*sigma_rt/eta0. Reduced pressure is
    # P=r*p/eta0=2e*(L V-2c U)-S. Pressure density supplies b*P in D S.
    L = l*(l+1.)
    c = 1.-b/3.
    return np.array([[b-2.,L,0.,0.],[-1.,1.,0.,1./e],
                     [12*e*c*c,-6*L*e*c,1-b,L],[-6*e*c,2*e*(2*L-1),-1.,-2.]])


def solve(k,l,b,extra=()):
    # Short propagations avoid cancellation for large degree. Each state is
    # on the outer side of the sheet at its radius.
    radii = np.unique(np.r_[k.c,k.tops,k.r,extra])
    idx = np.searchsorted(radii,k.r)
    eta = k.eta[np.searchsorted(k.tops,radii[1:])]/mf.ETA0
    size = 4*len(radii)
    a = np.eye(size)
    a[1],a[2] = a[-4].copy(),a[-1].copy()
    rhs = np.zeros((size,len(k.r)))
    rhs[4*idx+2,np.arange(len(idx))] = k.r*mf.G/mf.ETA0
    e = np.array([matrix(l,m,b) for m in eta])
    w,v = np.linalg.eig(e)
    h = np.log(radii[1:]/radii[:-1])
    transition = (v*np.exp(w*h[:,None])[:,None,:])@np.linalg.inv(v)
    assert np.max(abs(transition.imag))<1.e-8
    for j,p in enumerate(transition.real):
        a[4*j+4:4*j+8,4*j:4*j+4] = -p
    state = np.linalg.solve(a,rhs).reshape(-1,4,len(k.r))
    return radii,idx,state


class Mass(Smooth):
    def __init__(self,b):
        super().__init__()
        self.b = b
        self.s = np.r_[self.coordinate(self.r),0.]
        self.ds = -np.diff(self.s)
        self.weight = self.rho(self.r)
        if b:
            for l in range(1,32):
                _,idx,y = solve(self.k,l,b)
                self.op.response[l] = y[idx,:2]

    def rho(self,r):
        return (r/C)**(-self.b)

    def coordinate(self,r):
        n = 3.-self.b
        return (r**3*self.rho(r)-C**3)/n

    def radius(self,s):
        return C*(1+(3.-self.b)*s/C**3)**(1./(3.-self.b))

    def loads(self,p,z,m):
        return super().loads(p,z,m/self.rho(R-z))*self.weight[:,None]

    def flux(self,x):
        f = super().flux(x)
        f[:-1] *= self.weight[:,None]
        return f

    def advance(self,x,p,z,step,reload):
        dt = step*1.e6
        s = self.coordinate(R-z)
        u,v = self.velocity(self.coefficients(x),p,s)
        sm = s+.5*dt*u
        assert sm.min()>0.
        pm = turn(p,.5*dt[:,None]*v)
        mid = reload(pm,R-self.radius(sm))
        u,v = self.velocity(self.coefficients(mid),pm,sm)
        v -= (pm+p)*(((v*p).sum(1)/(1+(pm*p).sum(1)))[:,None])
        assert (s+dt*u).min()>0.
        return turn(p,dt[:,None]*v),R-self.radius(s+dt*u)

    def advect(self,x,pos,z,dt):
        return self.advance(x,pos,z,dt,lambda *args:x)


def test():
    from area267 import W
    rng = np.random.default_rng(269)
    g = Smooth()
    for l in (1,2,3,8,15,31):
        _,idx,y = solve(g.k,l,0.)
        np.testing.assert_allclose(y[idx,:2],g.op.response[l],atol=1.e-24,rtol=1.e-8)
        for actual,expected in [(-y[-1,2]*mf.ETA0/R/mf.G,g.k.KH[l]),
                                (y[0,2]*mf.ETA0/C/mf.G,g.k.KC[l])]:
            np.testing.assert_allclose(actual,expected,atol=1.e-11,rtol=1.e-10)
        np.testing.assert_allclose(y[-1,1],g.k.KV[l],rtol=1.e-9,atol=1.e-30)
    for label,b in PROFILES.items():
        h = Mass(b)
        r = rng.uniform(C+1,R-300.e3,3000)
        z = R-r
        p = rng.normal(size=(len(z),3))
        p /= np.linalg.norm(p,axis=1)[:,None]
        np.testing.assert_allclose(h.radius(h.coordinate(r)),r,atol=1.e-7,rtol=0.)
        np.testing.assert_allclose((h.coordinate(r+.1)-h.coordinate(r-.1))/.2,
                                   r**2*h.rho(r),rtol=1.e-7)
        m = rng.normal(size=len(z))*1.e17
        x = h.loads(p,z,m)
        c = h.op.coefficients(x)[:,0]
        u,_ = h.velocity(h.coefficients(x),p,h.coordinate(r))
        work = m@(mf.thermo_ratio(z/1.e3)*u/h.rho(r)/r**2)
        power = (W*(c*x.conj()).real*h.r[:,None]**2).sum()
        assert power<0
        np.testing.assert_allclose(power,work,rtol=1.e-9)
        a = h.op.response[:,:,0,:]*h.r[None,:,None]**2
        residual = abs(a-a.transpose(0,2,1)).max()/abs(a).max()
        assert residual<1.e-9
        print(label,b,residual,power/work-1)
        if not b:
            np.testing.assert_allclose(x,g.loads(p,z,m),atol=1.e-6,rtol=1.e-9)


def history(code,label):
    assert code in CODES and label in ('lower','whole')
    folder = OUT/label
    folder.mkdir(exist_ok=True)
    d = supply(code,500)
    g = Mass(PROFILES[label])
    def advance(g,x,p,z,step,reload):
        return g.advance(x,p,z,step,reload)
    run(code,'limited',start_age=500,events=d,solver=g,folder=folder,advance=advance)


if __name__=='__main__':
    if len(sys.argv)==1:
        test()
    else:
        history(*sys.argv[1:])
