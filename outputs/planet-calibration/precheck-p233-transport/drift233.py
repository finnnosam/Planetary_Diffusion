"""Long-wave horizontal advection within the existing, radially stratified flow."""
import numpy as np
from planet_tectonics import mantle_flow as mf


def horizontal(k, radii, limit):
    """Response in m/year per kg/m². Propagate the CMB boundary values to each receiver."""
    src = np.append(k.r,k.transition)
    v = np.zeros((len(radii),limit+1,len(src)))
    for l in range(1,limit+1):
        dec = []
        for et in k.eta:
            w,b = np.linalg.eig(mf.system_matrix(l,et/mf.ETA0))
            dec.append((w.real,b.real,np.linalg.inv(b.real)))
        surface = k._between(dec,k.a,k.c)
        A = surface[np.ix_([0,3],[1,2])]
        for j,r in enumerate(src):
            jump = r*mf.G/mf.ETA0
            vc,rc = np.linalg.solve(A,-k._between(dec,k.a,r)[[0,3],2]*jump)
            for i,x in enumerate(radii):
                P = k._between(dec,x,k.c)
                v[i,l,j] = P[1,1]*vc+P[1,2]*rc
                if r<x:
                    v[i,l,j] += k._between(dec,x,r)[1,2]*jump
    return (v[:,:,:-1]+v[:,:,[-1]]*k.interface_load[:limit+1])*3.15576e7


def levels(k,fine):
    if not fine:
        return np.linspace(mf.Z_660_M,mf.Z_EXIT_M,45)
    z = k.a-np.r_[k.tops,k.r]
    return np.unique(np.r_[np.linspace(mf.Z_660_M,mf.Z_EXIT_M,89),
                           z[(z>mf.Z_660_M)&(z<mf.Z_EXIT_M)]])


class Drift:
    def __init__(self,f,limit=8,fine=False):
        self.f,self.limit = f,limit
        self.rows = []
        k = f.kernels
        self.depth = levels(k,fine)
        v = horizontal(k,np.r_[k.a,k.a-self.depth],limit)
        np.testing.assert_allclose(v[0],k.KV[:limit+1]*3.15576e7,rtol=1.e-7,atol=1.e-16)
        self.v = v[1:,mf.alm_l(limit)]
        self.keep = mf.alm_l(f.lmax)<=limit

    def prepare(self):
        f = self.f
        loads = f.record.layer_loads(f.z_cut,len(f.radii),f.g.radius,f.lmax,factor=f.factor)
        np.testing.assert_allclose(f.kernels.surface(loads)[0]/f.rho_m,f.H,atol=1.e-7)
        self.potential = np.einsum('ijk,kj->ij',self.v,loads[:,self.keep])

    def move(self,r,dt_myr,arrival):
        # After vertical advance, time in the lower mantle is at most one step
        # (including partial travel if a parcel just crossed).
        use = r.z>mf.Z_660_M
        p = r.pos[use]
        elapsed = np.minimum(dt_myr*1e6,(r.z[use]-mf.Z_660_M)/r.v_lm)
        depth = r.z[use]-.5*r.v_lm*elapsed
        v = np.zeros_like(p)
        x = np.interp(depth,self.depth,np.arange(len(self.depth)))
        for i,a in enumerate(self.potential):
            w = 1-abs(x-i)
            select = w>0
            if select.any():
                v[select] += w[select,None]*mf.gradient(a,self.limit,p[select])
        speed = np.linalg.norm(v,axis=1)
        t = elapsed/(self.f.g.radius-depth)
        angle = speed*t
        q = np.cos(angle[:,None])*p+(t*np.sinc(angle/np.pi))[:,None]*v
        np.testing.assert_allclose(np.linalg.norm(q,axis=1),1.,atol=1.e-9)
        r.pos[use] = q
        self.rows.append(dict(age=-arrival,mean_mm_yr=np.average(speed,weights=r.mass[use])*1000,
                              max_mm_yr=speed.max()*1000,max_deg=np.rad2deg(angle).max()))
