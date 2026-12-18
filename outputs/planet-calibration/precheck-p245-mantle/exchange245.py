"""Pressure projection for volume added by a slab crossing into the free mantle."""
import numpy as np


class Exchange:
    def __init__(self,g):
        self.g = g
        n = g.n
        # Diagonalize the angular finite-volume Laplacian in longitude and colatitude.
        # Fluxes use exactly the same edges as the Stokes volume calculation.
        edges = g.sin_edge.ravel()
        base = np.diag(np.r_[edges,0]+np.r_[0,edges])-np.diag(edges,1)-np.diag(edges,-1)
        a = np.sqrt(g.area.ravel())
        m = 4*np.sin(np.arange(n+1)*np.pi/(2*n))**2
        mat = base+np.eye(n)*m[:,None,None]/g.sin_mid
        w,u = np.linalg.eigh(mat/a[:,None]/a)
        self.basis = u/a[:,None]
        self.basis = self.basis.astype(complex)
        # Solve one radial Green column per angular mode. The source depth is fixed.
        dz = g.faces[0]-g.faces[1]
        r = self.conductance = g.faces**2/dz
        r[0] *= 2
        r[-1] = 0.
        diagonal = (r[1:]+r[:-1])+w[...,None]*dz
        rhs = np.zeros_like(diagonal)
        rhs[...,g.layer] = 1.
        for i in range(1,len(r)-1):
            s = r[i]/diagonal[...,i-1]
            diagonal[...,i] -= s*r[i]
            rhs[...,i] += s*rhs[...,i-1]
        for i in range(len(r)-2,-1,-1):
            rhs[...,i] /= diagonal[...,i]
            if i>0:
                rhs[...,i-1] += r[i]*rhs[...,i]
        self.green = rhs

    def flux(self,source):
        g = self.g
        a = np.fft.rfft(source,axis=1).T
        b = self.basis.transpose(0,2,1)@a[...,None]
        p = self.basis@(b*self.green)
        p = np.fft.irfft(p.transpose(2,1,0),axis=-1)
        dz = g.faces[0]-g.faces[1]
        down = np.zeros((len(g.faces),g.n,2*g.n))
        down[0] = -self.conductance[0]*p[0]*g.area
        down[1:-1] = -np.diff(p,axis=0)*self.conductance[1:-1,None,None]*g.area
        east = (p-np.roll(p,-1,axis=2))*dz/g.sin_mid
        south = np.zeros_like(east)
        south[:,:-1] = -np.diff(p,axis=1)*g.sin_edge*dz
        return down,south,east


def injection(g,e,t,dt):
    take = (e.enter>=t)&(e.enter<t+dt)
    ij = tuple(v[take] for v in e.bins)
    vol = np.zeros(g.shape[1:])
    heat = np.zeros_like(vol)
    np.add.at(vol,ij,e.d['area'][take]*95000/dt)
    np.add.at(heat,ij,e.d['mass'][take]/dt)
    return vol,heat
