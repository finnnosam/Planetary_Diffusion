"""Free thermal field between the 300 km cut and the impermeable core."""
from unittest.mock import patch
import numpy as np
from numba import njit
from profiles247 import R, B, RADII, mf, kernels
from flow245 import Shell, SEC, adjoint, FACTORS
import flow245

KAPPA = 1.e-6*SEC                    # m² / Myr
CP = 1250.
ZCORE = (R-mf.CMB_RADIUS_M)/1.e3
# Storage units are kg of equivalent surface thermal anomaly per cubic metre.
# At the core: c*F = rho*alpha*dT and energy density = rho*Cp*dT.
PER_J = mf.ALPHA_LM_BASE/(CP*mf.thermo_ratio(ZCORE))
WALL = 1500.*mf.prem_lower_mantle_density(ZCORE)*CP*PER_J


@njit(cache=True)
def diffuse(c,volume,radial,south,east,wall,dt):
    # Single conservative exchange per shared face. Insulating at the top.
    delta = np.zeros_like(c)
    nz,ny,nx = c.shape
    added = 0.
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                b = c[k,i,j]
                if k+1<nz:
                    a = radial[k+1,i]*(b-c[k+1,i,j])
                    delta[k,i,j] -= a
                    delta[k+1,i,j] += a
                elif wall>=0.:
                    a = 2*radial[k+1,i]*(wall-b)
                    delta[k,i,j] += a
                    added += a
                if i+1<ny:
                    a = south[i]*(b-c[k,i+1,j])
                    delta[k,i,j] -= a
                    delta[k,i+1,j] += a
                a = east[i]*(b-c[k,i,j-1])
                delta[k,i,j] -= a
                delta[k,i,j-1] += a
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                c[k,i,j] += dt*delta[k,i,j]/volume[k,i,0]
    return added*dt


class Thermal(Shell):
    def __init__(self,n=48,refine=1,degree=8,opened=False,profile='sh08'):
        super().__init__(n,1,degree)
        self.opened = opened
        self.refine = refine
        count = (51 if opened else 52)*refine
        bottom = R-2850e3 if opened else mf.CMB_RADIUS_M
        self.faces = np.linspace(R-300e3,bottom,count+1)
        self.volume = -np.diff(self.faces**3)[:,None,None]*self.area/3.
        self.shape = count,n,2*n
        self.layer = np.searchsorted(-self.faces,-B)-1
        # Preserve all eight exact pending upper load radii independently.
        self.r = np.r_[(self.faces[1:]+self.faces[:-1])*.5,RADII[:8]]
        self.factor = mf.thermo_ratio((R-self.r)/1e3)/self.r**2
        k,self.p = kernels(profile,tuple(self.r))
        with patch.multiple(flow245,K=k,PARTIAL=self.p,RADII=self.r):
            self.k = flow245.potential(np.r_[self.faces,B],degree)[:-1,mf.alm_l(degree)]
        if not opened:
            # The transfer at zero distance contains eigensolver roundoff.
            assert np.max(abs(self.k[-1]))<1.e-10*np.max(abs(self.k))
            self.k[-1] = 0.
        dz = self.faces[0]-self.faces[1]
        self.radial = KAPPA*self.faces[:,None]**2*self.area.T/dz
        self.south = KAPPA*dz*self.sin_edge.ravel()
        self.east = KAPPA*dz/self.sin_mid.ravel()
        loss = self.radial[:-1]+self.radial[1:]
        loss[-1] += self.radial[-1]
        loss[:,:-1] += self.south
        loss[:,1:] += self.south
        self.rate = np.max((loss+2*self.east)/self.volume[:,:,0])

    def conduct(self,c,dt,wall=-1.):
        sub = max(1,int(np.ceil(dt*self.rate/.9)))
        return sum(diffuse(c,self.volume,self.radial,self.south,self.east,wall,dt/sub) for _ in range(sub))

    def thermal(self,c,l,center=True):
        # Remove the spherical mean analytically to prevent a uniform core
        # flux leaking into even harmonics on the finite-volume grid.
        a = c*self.volume
        if center:
            a -= a.sum((1,2))[:,None,None]*self.area/(4*np.pi)
        out = np.zeros((len(self.r),(l+1)*(l+2)//2),complex)
        out[:-8] = np.stack([adjoint(m,l) for m in a])*self.factor[:-8,None]
        out[:,0] = 0.
        return out

    def incoming(self,e,t,l):
        p,j,m = e.upper(t)
        x = np.zeros((len(self.r),(l+1)*(l+2)//2),complex)
        for layer in range(8):
            a = j==layer
            x[layer-8] = mf.point_alm(p[a],m[a]*FACTORS[layer]/RADII[layer]**2,l)
        return x

    def flow(self,x):
        s = (self.p.interface_load[mf.alm_l(self.limit)].T*x).sum(0)
        q = self.flux(x,s)
        if not self.opened:
            assert not q[0][-1].any()
        return q


def conduction(faces,steps=1,years=250):
    """Same shell, spherically symmetric diffusion, no circulation or slabs."""
    volume = -np.diff(faces**3)*4*np.pi/3
    k = KAPPA*faces**2*4*np.pi/(faces[0]-faces[1])
    sub = max(1,int(np.ceil(np.max((k[:-1]+2*k[1:])/volume)/(.9*steps))))
    c = np.zeros_like(volume)
    flux = np.zeros_like(faces)
    total = 0.
    for tick in range(years*steps):
        delta = 0.
        for _ in range(sub):
            flux[1:-1] = k[1:-1]*np.diff(c)
            flux[-1] = 2*k[-1]*(WALL-c[-1])
            c += np.diff(flux)/(volume*sub*steps)
            delta += flux[-1]/sub
        total += delta/steps
    np.testing.assert_allclose(total,c@volume,rtol=1.e-12)
    return delta/(SEC*PER_J*1.e12),c


def verify():
    g = Thermal()
    rng = np.random.default_rng(247)
    field = rng.random(g.shape)
    initial = (field*g.volume).sum()
    g.conduct(field,1.)
    assert field.min()>=0 and field.max()<=1
    np.testing.assert_allclose((field*g.volume).sum(),initial,rtol=1.e-12)
    hot = np.zeros(g.shape)
    supplied = sum(g.conduct(hot,1.,WALL) for _ in range(20))
    assert hot.min()>=0 and hot.max()<=WALL
    np.testing.assert_allclose((hot*g.volume).sum(),supplied,rtol=1.e-12)
    assert np.ptp(hot,axis=(1,2)).max()<1.e-10
    # Use the same stable substep count for the one-dimensional check.
    steps = max(1,int(np.ceil(g.rate/.9)))
    _,expected = conduction(g.faces,steps,20)
    np.testing.assert_allclose(hot[:,0,0],expected,atol=1.e-11)
    x = g.thermal(hot,31)
    assert abs(g.p.geoid(x)).max()<1.e-9
    print('Wall',WALL,'raw geoid leakage',abs(g.p.geoid(g.thermal(hot,31,False))).max(),
          'corrected',abs(g.p.geoid(x)).max())


if __name__=='__main__':
    verify()
