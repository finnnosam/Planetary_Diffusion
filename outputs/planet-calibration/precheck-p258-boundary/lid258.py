"""Surface velocity corrections in the same radial Stokes and volume-flux basis."""
import numpy as np
import ducc0
from run258 import OUT,L,base,R
from flow245 import B,SEC,mf,SHEET
from pressure253 import DRHO,RHO
from profiles247 import kernels
from boundary252 import finish
from boundary244 import imposed
from boundary252 import response
from motion258 import D

# Toroidal state is velocity W and r*sigma_rt/eta0.
# Inside a layer W is a sum of r^l and r^(-l-1). At both sides
# of a viscosity jump the same two-component state is used.
def toroidal(g,l,lid=R):
    k = g.p
    radii = np.unique(np.r_[g.faces,k.tops,k.c,lid])
    powers = np.array([l,-l-1.])
    state = np.array([1.,0.])
    total = np.zeros(len(radii))
    error = 0.
    for i,(a,b) in enumerate(zip(radii[:-1],radii[1:])):
        eta = k.eta[np.searchsorted(k.tops,b)]/mf.ETA0
        basis = np.stack([np.ones(2),eta*(powers-1.)])
        c = np.linalg.solve(basis,state)
        error = max(error,np.linalg.norm(basis@c-state)/np.linalg.norm(state))
        h = np.log(b/a)
        # Integral of r W dr, exact including the logarithm for l=1.
        u = powers+2
        fac = np.divide(np.expm1(u*h),u,out=np.full(2,h),where=u!=0)
        total[i+1] = total[i]+a*a*(c@fac)
        state = basis@(c*np.exp(powers*h))
        if b==lid:
            target = state.copy()
    # All tracked mantle faces are deeper than the imposed motion.
    w = -np.diff(total[np.searchsorted(radii,g.faces)])/target[0]
    assert w.min()>0. and error<1.e-11
    if l==1:
        np.testing.assert_allclose(w,-np.diff(g.faces**3)/(3*lid),rtol=1.e-12)
        assert abs(state[1]/state[0])<1.e-12
    return w*SEC


def curl(alm,n):
    # One streamfunction at each corner. Both faces sharing a corner
    # use the identical value. Poles each have a single shared value.
    a = alm*np.exp(.5j*np.pi/n*mf.alm_m(L))
    v = np.stack([ducc0.sht.synthesis_2d(alm=b[None],spin=0,lmax=L,geometry='CC',
                                         ntheta=n+1,nphi=2*n,nthreads=1)[0] for b in a])
    v[:,0] = v[:,0,:1]
    v[:,-1] = v[:,-1,:1]
    return np.roll(v[:,1:],1,axis=2)-v[:,1:],np.diff(v,axis=1)


def poloidal(g,pressure=False,lid=R):
    # Homogeneous response per unit extra tangential velocity, including
    # its own change in transition mass. The sheet law still uses the
    # original free-surface-slip admittance, as in pass 244.
    k = g.p
    adm = response(k)/SEC
    out = np.zeros((len(g.faces),32))
    endpoint = np.zeros((3,32))
    geoid_terms = np.zeros((3,32))
    motion = np.zeros((2,32,2))
    radial = np.zeros(32)
    for l in range(1,32):
        dec = []
        for et in k.eta:
            w,v = np.linalg.eig(mf.system_matrix(l,et/mf.ETA0))
            dec.append((w.real,v.real,np.linalg.inv(v.real)))
        def matrix(r):
            core = (np.eye(4) if r==k.c else k._between(dec,r,k.c))[:,[1,2]]
            sheet = k._between(dec,r,B)[:,2]*B*mf.G/mf.ETA0 if r>B else np.zeros(4)
            return np.column_stack((core,sheet))
        top = matrix(R)
        mid = matrix(B)
        # Solve for core tangential velocity, core normal stress and sheet.
        if pressure:
            # p/g just below the sheet includes both the normal traction
            # and the viscous contribution to the normal stress.
            eta = k.eta[np.searchsorted(k.tops,B)]
            pg = (2*eta*(l*(l+1)*mid[1]-2*mid[0])-mf.ETA0*mid[2])/(B*mf.G)
            law = (np.array([0.,0.,RHO])-DRHO*pg)/np.linalg.norm(DRHO*pg)
        else:
            law = 2*mid[0]+[0.,0.,adm[l]]
        # With no body loads in the outer layer, propagate the original
        # surface speed and normal stress down from the free boundary.
        through = np.eye(4) if lid==R else k._between(dec,R,lid)
        motion[:,l] = np.linalg.inv(through)[:2,[1,2]]
        if lid==R:
            a = np.vstack((top[:2],law))
            y = np.linalg.solve(a,[0.,1.,0.])
            np.testing.assert_allclose(a@y,[0.,1.,0.],atol=1.e-8,rtol=0.)
            assert (top@y)[3]>0.
            stress = top[2]@y
        else:
            # Extend the unknowns by the jump in tangential stress.
            inner = matrix(lid)
            outside = np.column_stack([top,through[:,3]])
            a = np.vstack([outside[[0,3]],np.r_[inner[1],0.],np.r_[law,0.]])
            sol = np.linalg.solve(a,[0.,0.,1.,0.])
            y = sol[:3]
            np.testing.assert_allclose(a@sol,[0.,0.,1.,0.],atol=1.e-8,rtol=0.)
            jump = np.linalg.solve(through,outside@sol)-inner@y
            np.testing.assert_allclose(jump,[0.,0.,0.,sol[-1]],atol=1.e-7,rtol=1.e-8)
            assert sol[-1]<0.
            radial[l] = inner[0]@y
            stress = outside[2]@sol
        for j,r in enumerate(g.faces):
            out[j,l] = (matrix(r)[0]@y)*r*r*SEC/(l*(l+1))
        h = -stress*mf.ETA0/R/mf.G
        core = y[1]*mf.ETA0/k.c/mf.G
        scale = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*l+1))
        endpoint[:,l] = [scale*(h+core*(k.c/R)**(l+2)+y[2]*(B/R)**(l+2)),h/3300,y[2]]
        geoid_terms[:,l] = scale*np.array([h,core*(k.c/R)**(l+2),y[2]*(B/R)**(l+2)])
    np.testing.assert_array_equal(out[-1],np.zeros(32))
    return out,endpoint,motion,radial,geoid_terms


class Lid:
    def __init__(self,g,mode,depth=None):
        self.g,self.mode = g,mode
        self.pressure = mode in ('dynamic','buriedT')
        if depth is None:
            depth = 80.e3 if mode.startswith('buried') else 0.
        assert 0<=depth<=300.e3
        self.radius = R-depth
        assert max(g.r.max(),g.faces.max())<=self.radius
        self.free = kernels('sh08',tuple(g.r))[0] if self.pressure else g.p
        self.f,self.end,self.motion,self.radial,self.terms = poloidal(g,self.pressure,self.radius)
        self.tor = np.zeros((len(g.faces)-1,L+1))
        for l in range(1,L+1):
            self.tor[:,l] = toroidal(g,l,self.radius)
        self.vel = np.load(OUT/'vel.npy')
        self.low = D<=L
        self.ell = D[self.low]
        np.testing.assert_array_equal(self.ell,mf.alm_l(L))

    def velocity(self,t):
        v,w = self.vel[t].copy()
        if self.mode=='fixed':
            v.fill(0.)
        if self.mode in ('fixed','conv'):
            w.fill(0.)
        if self.mode=='nospin':
            w[D==1] = 0.
        return v*(self.radius/R),w*(self.radius/R)

    def background(self,x,s,ell):
        free = (self.free.KV[ell].T*x).sum(0)
        load = (self.free.KH[ell].T*x).sum(0)
        if self.pressure:
            free += SHEET.KV[ell,0]*s
            load += SHEET.KH[ell,0]*s
        return self.motion[:,ell,0]*free-self.motion[:,ell,1]*(R*mf.G/mf.ETA0)*load

    def correction(self,x,t,s=None):
        v,w = self.velocity(t)
        ell = self.ell
        free = self.background(x,s,ell)[1]
        return self.f[:,ell]*(v[self.low]-free),self.tor[:,ell]*w[self.low]

    def endpoint(self,x,v,s=None):
        free = self.background(x,s,D)[1]
        if self.pressure:
            y = finish(self.g,x,s)
        else:
            y = base.endpoint(self.g,x,'partial')
        return y+self.end[:,D]*(v-free)


def check():
    g = base.Thermal(48,1,L)
    lid = Lid(g,'full')
    rng = np.random.default_rng(258)
    x = rng.normal(size=(len(g.r),len(D)))*1.e5
    x[:,0] = 0.
    y = base.endpoint(g,x,'partial')
    free = g.p.surface(x)[1]
    np.testing.assert_array_equal(lid.endpoint(x,free),y)
    for v in (free,np.zeros_like(free),lid.velocity(1)[0]):
        ref = np.stack(imposed(g.r,x,True,v))
        val = lid.endpoint(x,v)
        diff = abs(ref-val).max(1)/abs(val).max(1)
        print('endpoint relative errors',diff)
        assert max(diff)<1.e-5
    # Unit positive z-axis rotation has toroidal potential -cos(theta)*R.
    a = np.zeros(len(lid.ell),complex)
    a[1] = -R*np.sqrt(4*np.pi/3)/SEC
    south,east = curl(lid.tor[:,lid.ell]*a,g.n)
    np.testing.assert_allclose(south,0.,atol=1.e-10)
    np.testing.assert_allclose(east*g.delta/g.volume,1.,atol=1.e-11,rtol=0.)
    for t in (1,125,250):
        p,b = lid.correction(x[:,lid.low],t)
        q = base.Thermal.faces_from_potential(g,np.zeros((len(g.faces),g.n,2*g.n)))
        s,e = curl(b,g.n)
        _,err = base.check((q[0],s,e),g.volume)
        assert err<1.e-10
        print('toroidal flux closure',t,err)
    # Superpose the no-load fixed-velocity response on the open
    # solution and recover both imposed speed and transition pressure.
    from pressure253 import traces,solve
    lid = Lid(g,'dynamic')
    n,v,_ = traces(g)
    therm = rng.normal(size=len(D))*1.e5
    therm[0] = 0.
    s = solve(n+v,x,therm,31)
    free = lid.free.surface(x)[1]+SHEET.KV[D,0]*s
    np.testing.assert_array_equal(lid.endpoint(x,free,s),finish(g,x,s))
    # Independent fixed-lid solution with no sheet, plus its response
    # to the computed sheet. Include the direct gravitational load.
    u = lid.velocity(1)[0]
    y = lid.endpoint(x,u,s)
    ref = np.stack(imposed(np.r_[g.r,B],np.vstack((x,y[2])),False,u))
    errors = abs(y[:2]-ref[:2]).max(1)/abs(y[:2]).max(1)
    print('pressure endpoint errors',errors)
    assert max(errors)<1.e-5


if __name__=='__main__':
    check()
