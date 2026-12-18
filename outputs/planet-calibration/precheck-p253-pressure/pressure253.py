"""Dynamic pressure and radial traction at a thermally displaced phase change."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p252-transit'))
from boundary252 import B, DRHO, OUT as PREV, mf, L, Thermal, response, SEC, save, read, R
from phase252 import Phase, RHO

OUT = PREV.parent/'earth-pressure-253'
OUT.mkdir(exist_ok=True)


def traces(g):
    # Positive compression. Unit surface mass at each radius. Values are
    # divided by gravity so the pressure and the sheet share kg/m² units.
    k = g.p
    eta = k.eta[np.searchsorted(k.tops,B)]
    lower_eta = k.eta[np.searchsorted(k.tops,B)-1]
    assert 0<B-k.tops[np.searchsorted(k.tops,B)-1]<50
    normal = np.zeros((32,len(g.r)+1))
    visc = np.zeros_like(normal)
    adm = response(k)
    for l in range(1,32):
        dec = []
        for e in k.eta:
            w,v = np.linalg.eig(mf.system_matrix(l,e/mf.ETA0))
            dec.append((w.real,v.real,np.linalg.inv(v.real)))
        top = k._between(dec,R,k.c)
        mid = k._between(dec,B,k.c)
        for j,r in enumerate(np.r_[k.r,B]):
            a = k._between(dec,R,r)@np.array([0.,0.,r*mf.G/mf.ETA0,0.])
            base = np.linalg.solve(top[np.ix_([0,3],[1,2])],-a[[0,3]])
            x = mid[:,[1,2]]@base
            # Match FlowKernels' summation order before subtracting nearly
            # cancelling terms for deep loads at high degree.
            x[0] = mid[0,1]*base[0]+mid[0,2]*base[1]
            if r<B:
                x += k._between(dec,B,r)[:,2]*r*mf.G/mf.ETA0
            normal[l,j] = -x[2]*mf.ETA0/(B*mf.G)
            visc[l,j] = 2*eta*(l*(l+1)*x[1]-2*x[0])/(B*mf.G)
            if r==B:
                np.testing.assert_allclose(x[0]*SEC,adm[l],atol=1.e-13)
                above = x[2]+B*mf.G/mf.ETA0
                np.testing.assert_allclose(above*mf.ETA0/(B*mf.G)+normal[l,j],1.)
            else:
                np.testing.assert_allclose(-2*x[0]*SEC/(3*adm[l]),k.interface_load[l,j],atol=1.e-9)
    return normal,visc,lower_eta/eta


def solve(pressure,x,thermal,l,rho=RHO):
    # p/g = A x + b S. At the perturbed radius, p/g - rho*h = Peq/g.
    # thermal = -DRHO * Peq/(RHO*g), S = DRHO*h. Mean is excluded.
    deg = mf.alm_l(l)
    p = pressure[deg]
    load = (p[:,:-1]*x.T).sum(1)
    den = rho-DRHO*p[:,-1]
    assert den.min()>0
    s = (RHO*thermal+DRHO*load)/den
    residual = rho*s-RHO*thermal-DRHO*(load+p[:,-1]*s)
    assert np.max(abs(residual))<1.e-11*max(1.,rho*np.max(abs(s)))
    return s


class Interface:
    def __init__(self,g,mode):
        self.mode = mode
        self.g = g
        self.phase = Phase(g,'spread')
        self.rows = self.phase.rows
        if mode in ('partial','spread'):
            return
        n,v,contrast = traces(g)
        self.pressure = dict(pressure=n+v,normal=n,contrast=n+v*contrast)[mode]

    def evaluate(self,e,c,x,t,l):
        if self.mode=='partial':
            return (self.g.p.interface_load[mf.alm_l(l)].T*x).sum(0)
        self.phase.pending(e,t)
        thermal = self.phase.load(c,l,t)
        if self.mode=='spread':
            return thermal
        s = solve(self.pressure,x,thermal,l)
        self.rows[-1].update(thermal_norm=np.linalg.norm(thermal),combined_norm=np.linalg.norm(s))
        return s


def checks():
    g = Thermal()
    n,v,jump = traces(g)
    upper = n+v
    upper[1:,-1] -= 1.
    rng = np.random.default_rng(253)
    x = rng.normal(size=(len(g.r),len(L)))
    t = rng.normal(size=len(L))
    x[:,0] = t[0] = 0.
    s = solve(n+v,x,t,31)
    np.testing.assert_allclose(s,solve(upper,x,t,31,RHO-DRHO),atol=1.e-12)
    np.testing.assert_allclose(solve(n*0,x,t,31),t,atol=1.e-12)
    np.testing.assert_array_equal(solve(n+v,x*0,t*0,31),0.)
    print('viscosity ratio',jump)
    save(OUT/'response.csv',[dict(degree=l,normal=n[l,-1],viscous=v[l,-1],
        denominator=RHO-DRHO*(n[l,-1]+v[l,-1])) for l in range(1,32)])


if __name__=='__main__':
    checks()
