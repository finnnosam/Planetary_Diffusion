"""Poloidal Stokes flow with laterally varying viscosity, in the pass 245 mantle.
Radius is in planet radii and velocity in a*g/eta0. Angular coefficients are
real orthonormal harmonics. The unknown stream function F gives
U=l(l+1)F/x², V=F'/x. This enforces incompressibility for every trial field.
"""
from pathlib import Path
import sys
from functools import lru_cache
import numpy as np
import ducc0

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p245-mantle'))
from flow245 import (K, PARTIAL, mf, RADII, R, SEC, B, FACTORS, L, prod, rms, OUT as OLD, save,
                     metrics, compare_depth, synth)
from compare245 import reference
from budget244 import OBS
OUT = OLD.parent/'earth-viscosity-246'
SPEED = R*mf.G/mf.ETA0
Z = (R-RADII)/1e3
TEMP = FACTORS/(mf.prem_lower_mantle_density(np.maximum(Z,670))*mf.ALPHA_GDH1*mf.alpha_ratio(Z))


def basis(knots,r):
    """Cubic Hermite value and first two derivatives at arbitrary radii."""
    i = (np.searchsorted(knots,r,side='right')-1).clip(0,len(knots)-2)
    h = knots[i+1]-knots[i]
    t = (r-knots[i])/h
    out = np.zeros((3,len(r),2*len(knots)))
    for a,row in zip(out,[
        [1-3*t*t+2*t**3,h*t*(1-t)**2,t*t*(3-2*t),h*t*t*(t-1)],
        [6*t*(t-1)/h,1-4*t+3*t*t,6*t*(1-t)/h,t*(3*t-2)],
        [(12*t-6)/h**2,(6*t-4)/h,(6-12*t)/h**2,(6*t-2)/h]]):
        a[np.arange(len(t))[:,None],2*i[:,None]+np.arange(4)] = np.stack(row,axis=1)
    return out


@lru_cache(None)
def radial(l,refine,aligned=False,extend=False):
    edges = np.unique(np.r_[K.c/R,K.tops/R,B/R,1.-2850e3/R])
    if aligned:
        edges = np.unique(np.r_[edges,1.-np.arange(700.,2850.,50.)*1e3/R])
    knots = np.r_[edges[0],(edges[:-1,None]+np.diff(edges)[:,None]*
                               (np.arange(1,refine+1)/refine)).ravel()]
    u,w = np.polynomial.legendre.leggauss(4)
    dr = np.diff(knots)[:,None]/2
    x = (knots[:-1,None]+dr*(1+u)).ravel()
    weight = (dr*w).ravel()
    eta = K.eta[np.searchsorted(K.tops,x*R)]/mf.ETA0
    f,d,dd = basis(knots,x)
    r = x[:,None]
    ll = l*(l+1)
    # 2 E:E integrated over the unit sphere. The last two channels
    # are tangential shear (spin 1) and trace-free in-plane strain (spin 2).
    strain = np.stack([np.sqrt(3)*ll*(d/r**2-2*f/r**3),
                       np.sqrt(ll)*(dd/r-2*d/r**2+ll*f/r**3),
                       np.sqrt(ll*(ll-2))*d/r**2])
    strain *= (x*np.sqrt(weight*eta))[None,:,None]
    matrix = strain.reshape(-1,f.shape[1])
    free = np.ones(f.shape[1],bool)
    free[[0,-2]] = False
    # Free-slip outer and core surfaces. Define the pressure at 660 km by
    # the same resistance as the radial reference, using its open admittance.
    b = B/R
    transition = ll*basis(knots,np.array([b]))[0,0]/b**2
    rot = np.linalg.qr(matrix[:,free],mode='r')
    admittance = b*b*np.linalg.norm(np.linalg.solve(rot.T,transition[free]))**2
    beta = 2/admittance
    energy = np.vstack((matrix,np.sqrt(beta)*b*transition))
    tri = np.linalg.qr(energy[:,free],mode='r')
    # Whiten in the radial dissipation norm. The two extra columns are
    # minimum-energy lifts for testing boundary reactions (unit radial speed).
    W = np.zeros((len(free),free.sum()))
    W[free] = np.linalg.inv(tri)
    lifts = np.zeros((len(free),2))
    lifts[0,0] = (K.c/R)**2/ll
    lifts[-2,1] = 1./ll
    lifts -= W@((energy@W).T@(energy@lifts))
    T = np.column_stack((W,lifts))
    np.testing.assert_allclose((energy@W).T@(energy@W),np.eye(W.shape[1]),atol=2.e-9)
    use = (x<B/R)&((x>1.-2850e3/R)|extend)
    force = -ll*basis(knots,RADII/R)[0]@T
    return dict(force=force,stress=strain[:,use]@T,depth=(1-x[use])*R/1.e3,
                sheet=beta*transition@W,top=W[-1],T=W,knots=knots)


class Modes:
    def __init__(self,lmax):
        self.lmax = lmax
        l,m = mf.alm_l(lmax),mf.alm_m(lmax)
        self.indices = np.r_[np.flatnonzero(l>0),np.flatnonzero(m>0)]
        self.l = l[self.indices]
        self.factor = np.r_[np.where(m[1:]>0,1/np.sqrt(2),1.),np.full((m>0).sum(),1j/np.sqrt(2))]
        self.nalm = len(l)

    def real(self,a):
        return (a[...,self.indices]/self.factor).real

    def complex(self,a):
        out = np.zeros((*a.shape[:-1],self.nalm),complex)
        out[...,1:] = a[...,:self.nalm-1]*self.factor[:self.nalm-1]
        i = self.indices[self.nalm-1:]
        out[...,i] += a[...,self.nalm-1:]*self.factor[self.nalm-1:]
        return out

    def angular(self,n,phi):
        # Return a pair of real tangential components for spins one and two.
        maps = []
        for spin in (0,1,2):
            a = []
            for j,y in zip(self.indices,self.factor):
                v = np.zeros((2 if spin else 1,self.nalm),complex)
                v[0,j] = y
                a.append(ducc0.sht.synthesis_2d(alm=v,lmax=self.lmax,spin=spin,geometry='F1',
                                              ntheta=n,nphi=2*n,phi0=phi,nthreads=1))
            maps.append(np.stack(a).reshape(len(a),-1))
        return maps


def geoid(x,h,c,s,degree):
    factor = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*degree+1))*(degree>0)
    return factor*((x*(RADII[:,None]/R)**(degree+2)).sum(0)+h+c*(K.c/R)**(degree+2)+s*(B/R)**(degree+2))


class Solver:
    def __init__(self,faces,limit=8,n=16,refine=1,phi=0.,*,aligned=False,extend=False):
        self.modes = m = Modes(limit)
        self.n = n
        self.groups = []
        self.angular = m.angular(n,phi)
        self.r = [radial(l,refine,aligned,extend) for l in range(1,limit+1)]
        self.depth = self.r[0]['depth']
        self.area = -np.diff(np.cos(np.arange(n+1)*np.pi/n))*np.pi/n
        self.degree = mf.alm_l(limit)
        size = len(self.r[0]['top'])
        self.ndof = size
        for l,p in enumerate(self.r,1):
            idx = np.flatnonzero(m.l==l)
            f = (basis(p['knots'],faces/R)[0]@p['T'])*R**2*SPEED*SEC
            self.groups.append((idx,p,f))

    def strain(self,z):
        f = np.empty((3,len(self.depth),len(self.modes.l)))
        for i,p,_ in self.groups:
            f[:,:,i] = p['stress'][:,:,:-2]@z[:,i]
        return f

    def perturb(self,z,weights):
        strain = self.strain(z)
        for a,y,w in zip(strain,self.angular,weights):
            a[:] = ((a@y)*w)@y.T
        out = np.empty((self.ndof+2,len(self.modes.l)))
        for i,p,_ in self.groups:
            out[:,i] = (p['stress'].transpose(0,2,1)@strain[:,:,i]).sum(0)
        return out

    def solve(self,x,delta,tol=1.e-7):
        m = self.modes
        loads = m.real(x)
        rhs = np.empty((self.ndof+2,len(m.l)))
        for i,p,_ in self.groups:
            rhs[:,i] = p['force'].T@loads[:,i]
        z = rhs[:-2].copy()
        den = np.linalg.norm(z)
        count = 0
        relative = 0.
        correction = np.zeros_like(rhs)
        if den and np.any(delta):
            w = (delta*self.area[None,:,None]).reshape(len(delta),-1)
            ww = np.tile(w,(1,2))
            weights = (w,ww,ww)
            res = -self.perturb(z,weights)[:-2]
            search = res.copy()
            power = (res*res).sum()
            while power>(tol*den)**2:
                ap = search+self.perturb(search,weights)[:-2]
                step = power/(search*ap).sum()
                z += step*search
                res -= step*ap
                other = (res*res).sum()
                search = res+other/power*search
                power = other
                count += 1
                if count>200:
                    raise ArithmeticError('Stokes solve failed to converge')
            correction = self.perturb(z,weights)
            relative = np.linalg.norm(rhs[:-2]-z-correction[:-2])/den
            assert relative<1.01*tol
        boundary = m.complex(rhs[-2:]-correction[-2:])
        core,h = boundary[0]/(K.c/R)**2,boundary[1]
        v,s = np.empty((2,len(m.l)))
        f = np.empty((len(self.groups[0][-1]),len(m.l)))
        for i,p,pot in self.groups:
            f[:,i] = pot@z[:,i]
            v[i] = p['top']@z[:,i]*SPEED
            s[i] = p['sheet']@z[:,i]
        s = m.complex(s)
        n = geoid(x,h,core,s,self.degree)
        return dict(n=n,h=h/3300,core=core,s=s,v=m.complex(v),f=m.complex(f),
                    iterations=count,residual=relative,power=(z*rhs[:-2]).sum())
