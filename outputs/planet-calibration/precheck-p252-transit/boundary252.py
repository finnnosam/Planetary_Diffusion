"""One linear internal boundary, with the same steady response as the partial Stokes solve."""
from pathlib import Path as File
import sys
import numpy as np
sys.path.insert(0,str(File(__file__).resolve().parents[1]/'precheck-p251-sinking'))
from run251 import OUT as LAST, Thermal, mf, R, save, read
from run249 import sheet, kernels, endpoint
from flow245 import B, SEC, SHEET

OUT = LAST.parent/'earth-transit-252'
OUT.mkdir(exist_ok=True)
DRHO = 212.
L = mf.alm_l(31)


def response(k):
    # m/Myr of radial motion per kg/m², positive outward. Reconstruct
    # the unique radial response to a unit mass at the transition.
    adm = np.zeros(32)
    for l in range(1,32):
        dec = []
        for eta in k.eta:
            w,v = np.linalg.eig(mf.system_matrix(l,eta/mf.ETA0))
            dec.append((w.real,v.real,np.linalg.inv(v.real)))
        top = k._between(dec,R,k.c)
        core = k._between(dec,B,k.c)
        jump = k._between(dec,R,B)[:,2]*B*mf.G/mf.ETA0
        base = np.linalg.solve(top[np.ix_([0,3],[1,2])],-jump[[0,3]])
        adm[l] = SEC*core[0,[1,2]]@base
    assert np.all(adm[1:]<0.)
    return adm


def coefficients(a,dt):
    # Solve dS/dt = -rate (S-S_eq). The degree-zero response is zero.
    u = -1.5*DRHO*a*dt
    change = -np.expm1(-u)
    mean = np.divide(change,u,out=np.ones_like(u),where=u>0.)
    return 1.-mean,change


def finish(g,x,s):
    k = kernels('sh08',tuple(g.r))[0]
    n = k.geoid(x)+SHEET.geoid(s[None])
    h = (k.surface(x)[0]+SHEET.surface(s[None])[0])/3300.
    return np.stack([n,h,s])


class Boundary:
    def __init__(self,g,mode):
        self.g = g
        self.mode = mode
        self.a = response(g.p)
        self.s = np.zeros(len(L),complex)
        self.low = L<=g.limit
        np.testing.assert_array_equal(L[self.low],mf.alm_l(g.limit))

    def advance(self,x,dt):
        g = self.g
        if self.mode=='open':
            return np.zeros(x.shape[1],complex)
        if self.mode=='partial':
            return sheet(g,x,'partial',g.limit)
        assert self.mode=='transient'
        eq = sheet(g,x,'partial',31)
        avg,end = coefficients(self.a[L],dt)
        delta = eq-self.s
        mean = self.s+avg*delta
        self.s += end*delta
        return mean[self.low]

    def final(self,x):
        if self.mode!='transient':
            return endpoint(self.g,x,self.mode)
        return finish(self.g,x,self.s)


def checks():
    g = Thermal()
    b = Boundary(g,'transient')
    random = np.random.default_rng(0)
    x = random.normal(size=(len(g.r),len(L)))+1j*random.normal(size=(len(g.r),len(L)))
    x[:,0] = 0.
    target = sheet(g,x,'partial',31)
    np.testing.assert_allclose(finish(g,x,target),endpoint(g,x,'partial'),atol=1.e-9)
    np.testing.assert_allclose(finish(g,x,0.*target),endpoint(g,x,'open'),atol=1.e-9)
    rate = -1.5*DRHO*b.a
    for dt in (.01,1.,20.):
        b.s[:] = 0.
        mean = b.advance(x,dt)
        end = b.s.copy()
        np.testing.assert_allclose(end,(1-np.exp(-rate[L]*dt))*target,atol=1.e-12)
        b.s[:] = 0.
        split = sum(b.advance(x,dt/10.) for _ in range(10))/10.
        np.testing.assert_allclose(split,mean,atol=1.e-12)
        np.testing.assert_allclose(end,b.s,atol=1.e-12)
        b.advance(x*0,dt)
        np.testing.assert_allclose(b.s,end*np.exp(-rate[L]*dt),atol=1.e-12)
    b.advance(x,100./rate[1:].min())
    np.testing.assert_allclose(b.s,target,atol=1.e-12)
    rows = [dict(degree=l,admittance=b.a[l],decay=1./rate[l],exchange=3./rate[l]) for l in range(1,32)]
    save(OUT/'clock.csv',rows)
    print('joint adjustment times in Myr',1./rate[[1,2,4,8,12,31]])


if __name__=='__main__':
    checks()
