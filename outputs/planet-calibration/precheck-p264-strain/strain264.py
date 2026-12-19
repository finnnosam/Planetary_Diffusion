"""Low-degree 3-D Stokes correction. Use the same basis for loads, work and reactions."""
import ducc0
from pulse264 import sys,Path,np,mf,R,YEAR,D,Grid
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p246-viscosity'))
from weak246 import basis,Modes,SPEED

C = mf.CMB_RADIUS_M/R
S = 1.-660.e3/R


def linear(knots,x):
    j = (np.searchsorted(knots,x)-1).clip(0,len(knots)-2)
    h = np.diff(knots)[j]
    t = (x-knots[j])/h
    a = np.zeros((2,len(x),len(knots)))
    i = np.arange(len(x))
    a[0,i,j],a[0,i,j+1] = 1-t,t
    a[1,i,j],a[1,i,j+1] = -1/h,1/h
    return a


class Radial:
    def __init__(self,k,l,refine):
        # F cubic Hermite, U=L F/r² and V=F'/r as in weak246. For
        # toroidal flow use angular speed T, velocity r*T*(rhat x grad Y).
        edges = np.unique(np.r_[C,k.tops/R,S,1.-2800.e3/R])
        knots = np.r_[edges[0],(edges[:-1,None]+np.diff(edges)[:,None]*
                                   (np.arange(1,refine+1)/refine)).ravel()]
        u,w = np.polynomial.legendre.leggauss(4)
        dr = np.diff(knots)[:,None]/2
        x = (knots[:-1,None]+dr*(1+u)).ravel()
        wt = (dr*w).ravel()
        eta = k.eta[np.searchsorted(k.tops,x*R)]/mf.ETA0
        f,d,dd = basis(knots,x)
        r = x[:,None]
        L = l*(l+1)
        weight = (x*np.sqrt(wt*eta))[:,None]
        pol = np.stack([np.sqrt(3)*L*(d/r**2-2*f/r**3),
                        np.sqrt(L)*(dd/r-2*d/r**2+L*f/r**3),
                        np.sqrt(L*(L-2))*d/r**2])*weight
        t,dt = linear(knots,x)
        tor = np.stack([np.sqrt(L)*r*dt,np.sqrt(L*(L-2))*t])*weight
        # Whiten the independent free DOFs by the background energy.
        free = np.ones(f.shape[1],bool)
        free[[0,-2]] = False
        a = pol.reshape(-1,len(free))
        b = tor.reshape(-1,len(knots))
        P = np.zeros((len(free),free.sum()))
        P[free] = np.linalg.inv(np.linalg.qr(a[:,free],mode='r'))
        # Remove the l=1 rigid rotation by imposing zero volume-integrated
        # angular momentum for the constant-density Boussinesq model.
        T = np.eye(len(knots))
        if l==1:
            net = (wt*x**4)@t
            T = np.linalg.qr(net[:,None],mode='complete')[0][:,1:]
            np.testing.assert_allclose(net@T,0,atol=1.e-13)
        T = T@np.linalg.inv(np.linalg.qr(b@T,mode='r'))
        lift = np.zeros((len(free),2))
        lift[0,0] = C**2/L
        lift[-2,1] = 1./L
        lift -= P@((a@P).T@(a@lift))
        Q = np.column_stack([P,lift])
        for trial in (a@P,b@T):
            np.testing.assert_allclose(trial.T@trial,np.eye(trial.shape[1]),atol=2.e-9)
        mask = x<S
        self.depth = (1-x[mask])*R/1.e3
        self.p = pol[:,mask]@Q
        self.t = tor[:,mask]@T
        y = k.r/R
        f,d,_ = basis(knots,y)
        self.force = -L*f@Q
        self.vel = np.stack([L*f/y[:,None]**2,d/y[:,None]])@P
        self.swirl = y[:,None]*linear(knots,y)[0]@T
        self.nt = T.shape[1]
        self.np = P.shape[1]


def angular(modes,n):
    maps = []
    for spin in (0,1,2):
        rows = []
        for j,f in zip(modes.indices,modes.factor):
            a = np.zeros((2 if spin else 1,modes.nalm),complex)
            a[0,j] = f
            rows.append(ducc0.sht.synthesis_2d(alm=a,lmax=modes.lmax,spin=spin,geometry='GL',
                                              ntheta=n,nphi=2*n,nthreads=1))
        data = np.stack(rows)
        if spin:
            # B harmonic is the quarter turn of the two E components.
            data = np.concatenate([data,np.stack([-data[:,1],data[:,0]],axis=1)])
        maps.append(data.reshape(len(data),-1))
    return maps


class Solver:
    def __init__(self,g,limit=8,n=16,refine=1,toroidal=True):
        self.g,self.n,self.limit,self.toroidal = g,n,limit,toroidal
        self.m = Modes(limit)
        self.low = D<=limit
        self.ind = np.flatnonzero(self.low)
        self.angular = angular(self.m,n)
        self.area = np.repeat(np.polynomial.legendre.leggauss(n)[1]*np.pi/n,2*n)
        self.groups = []
        for l in range(1,limit+1):
            r = Radial(g.k,l,refine)
            self.groups.append((np.flatnonzero(self.m.l==l),r))
        self.size = r.np
        self.width = r.np+(r.nt if toroidal else 0)
        self.depth = r.depth
        self.layer = np.minimum(50,((self.depth-300)/50).astype(int))
        z = np.r_[g.z[:50]/1000,2845.5]
        self.temp = 1./(mf.prem_lower_mantle_density(z)*mf.alpha_ratio(z)*mf.ALPHA_GDH1*
                        np.r_[np.full(50,50.e3),91.e3])
        self.l = D[self.low]

    def temperature(self,x,filter_width=1.):
        v = np.vstack([x[:50],x[50:].sum(0)])*self.temp[:,None]
        v *= np.exp(-.5*D*(D+1)*(filter_width*np.pi/31)**2)
        t = np.stack([ducc0.sht.synthesis_2d(alm=a[None],lmax=31,spin=0,geometry='GL',
                      ntheta=self.n,nphi=2*self.n,nthreads=1)[0].ravel() for a in v])
        return t[self.layer]

    def viscosity(self,x,contrast=100,mode='full',filter_width=1.):
        t = self.temperature(x,filter_width)
        delta = np.expm1(np.log(contrast)*np.clip(t/1300.,0.,1.))
        if mode=='mean':
            delta[:] = (delta@self.area/(4*np.pi))[:,None]
        if mode=='normalized':
            avg = (delta@self.area/(4*np.pi))[:,None]
            delta = (delta-avg)/(1.+avg)
            assert delta.min()>-1.
            np.testing.assert_allclose(delta@self.area,0.,atol=1.e-10)
        return delta,t

    def rhs(self,x):
        loads = self.m.real(x[:,self.low])
        b = np.zeros((self.width+2,len(self.m.l)))
        for ix,r in self.groups:
            f = r.force.T@loads[:,ix]
            b[:self.size,ix] = f[:-2]
            b[-2:,ix] = f[-2:]
        return b

    def perturb(self,u,wt):
        n,k = self.size,len(self.m.l)
        strain = np.zeros((3,len(self.depth),2*k))
        for ix,r in self.groups:
            strain[:,:,ix] = r.p[:,:,:n]@u[:n,ix]
            if self.toroidal:
                strain[1:,:,ix+k] = r.t@u[n:n+r.nt,ix]
        for row,y,w in zip(strain,self.angular,wt):
            v = row[:,:len(y)]
            v[:] = ((v@y)*w)@y.T
        out = np.zeros((self.width+2,k))
        for ix,r in self.groups:
            q = (r.p.transpose(0,2,1)@strain[:,:,ix]).sum(0)
            out[:n,ix] = q[:-2]
            out[-2:,ix] = q[-2:]
            if self.toroidal:
                out[n:n+r.nt,ix] = (r.t.transpose(0,2,1)@strain[1:,:,ix+k]).sum(0)
        return out

    def solve(self,x,delta,tol=1.e-7):
        b = self.rhs(x)
        u = b[:-2].copy()
        norm = np.linalg.norm(u)
        change = np.zeros_like(b)
        it = 0
        if norm and np.any(delta):
            w = delta*self.area
            ww = np.tile(w,(1,2))
            wt = (w,ww,ww)
            res = -self.perturb(u,wt)[:-2]
            direction = res.copy()
            power = (res*res).sum()
            while power>(tol*norm)**2:
                y = direction+self.perturb(direction,wt)[:-2]
                step = power/(direction*y).sum()
                u += step*direction
                res -= step*y
                other = (res*res).sum()
                direction = res+other/power*direction
                power = other
                it += 1
                if it>300:
                    raise ArithmeticError('Stokes iteration failed')
            change = self.perturb(u,wt)
        err = np.linalg.norm(b[:-2]-u-change[:-2])/max(norm,1.e-30)
        assert err<=tol*1.01
        work = (u*b[:-2]).sum()
        diss = (u*(u+change[:-2])).sum()
        defect = abs(work-diss)/max(1.,abs(work))
        assert defect<tol*1.1 and work>=0.
        q = self.m.complex(b[-2:]-change[-2:])
        core,h = q[0]/C**2,q[1]
        a = np.zeros((len(x),3,len(self.m.l)))
        for ix,r in self.groups:
            a[:,:2,ix] = (r.vel@u[:self.size,ix]).transpose(1,0,2)
            if self.toroidal:
                a[:,2,ix] = r.swirl@u[self.size:self.size+r.nt,ix]
        velocity = self.m.complex(a)*SPEED*YEAR
        d = self.l
        factor = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*d+1))*(d>0)
        geoid = factor*((x[:,self.low]*(self.g.r[:,None]/R)**(d+2)).sum(0)+h+core*C**(d+2))
        return dict(geoid=geoid,h=h/3300,core=core,velocity=velocity,u=u,work=work,
                    defect=defect,diss=diss,error=err,iterations=it,
                    toroid=(u[self.size:]**2).sum()/max(work,1.e-30))
