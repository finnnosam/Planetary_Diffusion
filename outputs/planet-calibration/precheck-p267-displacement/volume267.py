"""Minimum kinetic energy volume displacement from the first release of each slab."""
from area267 import R,C,CUT,OUT,D,W,np,mf,supply,areas,CODES
from stream267 import Stream,volume,L
from pulse264 import save


def angular():
    # Normalized square of the zonal reproducing kernel of degree 15.
    mu,w = np.polynomial.legendre.leggauss(40)
    p = np.polynomial.legendre.legvander(mu,31)
    q = (p[:,:16]@(2*np.arange(16)+1.))**2
    factor = (w*q)@p/(w@q)
    assert abs(factor[0]-1)<1.e-12 and abs(factor[-1])<1.e-12
    np.testing.assert_allclose(p@((2*np.arange(32)+1)*factor),2*q/(w@q),atol=1.e-8)
    return factor


def potentials(g):
    # For unit release per steradian minimize the angularly integrated
    # kinetic energy, integral [F²/r⁴ + r²(F'-source)²/L] ds for L>0.
    j = np.searchsorted(g.z,660.e3)-1
    s = g.s
    n = len(s)-1
    node,w = np.polynomial.legendre.leggauss(6)
    widths = g.ds.copy()
    widths[0] += volume(R-CUT)-s[0]
    a = s[1:,None]+.5*widths[:,None]*(node+1.)
    r = np.cbrt(C**3+3*a)
    t = (s[:-1,None]-a)/g.ds[:,None]
    basis = np.stack((1-t,t),2)
    weight = .5*widths[:,None]*w
    energy = np.einsum('ij,ijk,ijl->ikl',weight/r**4,basis,basis)
    radial = np.zeros((n+1,n+1))
    for i,m in enumerate(energy):
        radial[i:i+2,i:i+2] += m
    # Last nodal amplitude is fixed to zero at the core.
    deriv = -np.diff(np.eye(n+1)[:,:n],axis=0)/g.ds[:,None]
    source = np.eye(n)[j]/g.ds[j]
    norm = (r*r*weight).sum(1)
    stiffness = deriv.T@(norm[:,None]*deriv)
    rhs = deriv.T@(norm*source)
    f = np.zeros((32,n+1))
    v = np.zeros((32,n))
    f[0,:j+1] = 1.
    for l in range(1,len(f)):
        lam = l*(l+1.)
        mat = lam*radial[:n,:n]+stiffness
        f[l,:n] = np.linalg.solve(mat,rhs)
        v[l] = (deriv@f[l,:n]-source)/lam
        np.testing.assert_allclose(mat@f[l,:n],rhs,atol=np.max(abs(rhs))*1.e-10)
    flux = -np.diff(f,axis=1)-v*g.ds[None,:]*(np.arange(32)*(np.arange(32)+1))[:,None]
    np.testing.assert_allclose(flux,np.broadcast_to(np.eye(n)[j],flux.shape),atol=1.e-11,rtol=0.)
    assert np.all(f[:,-1]==0.) and f[0,0]==f[0,1]==1.
    return f[D].T,v[D].T


class Exchange(Stream):
    def __init__(self,code,d,midpoint=False):
        super().__init__(paired=True,midpoint=midpoint)
        self.vol = areas(code,d)*95.e3
        self.sent = np.zeros(len(self.vol),bool)
        self.window = angular()[D]
        self.df,self.dv = potentials(self)
        self.q = np.zeros(len(D),complex)
        self.rows = []

    def release(self,age,dt,ids,p):
        assert not self.sent[ids].any()
        self.sent[ids] = True
        added = self.vol[ids]
        self.q = mf.point_alm(p,added/(dt*1.e6),31)*self.window
        outflow = self.df[0,0]*self.q[0].real*np.sqrt(4*np.pi)*dt*1.e6
        np.testing.assert_allclose(outflow,added.sum(),rtol=1.e-10,atol=1.)
        self.rows.append(dict(age=age,count=len(ids),added=added.sum(),outflow=outflow))

    def coefficients(self,x):
        f,v = super().coefficients(x)
        return f+self.df*self.q,v+self.dv*self.q

    def finish(self,place,code):
        np.testing.assert_allclose(sum(r['outflow'] for r in self.rows),self.vol[self.sent].sum(),rtol=1.e-10)
        save(place/(code+'-volume.csv'),self.rows)


if __name__=='__main__':
    g = Exchange('local',supply('local',500))
    print(g.vol.sum(),angular()[[0,1,2,8,16,30]])
    print(g.df[:10,0])
