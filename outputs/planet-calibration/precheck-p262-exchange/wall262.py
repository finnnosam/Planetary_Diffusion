"""Signed heat markers outside an impermeable spherical core. Distances in metres."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p261-drift'))
from run261 import OUT as PRIOR,save,mf,R,data,RADII
from profiles247 import kernels
from planet_tectonics.slab_transport import Interior
from thermal247 import KAPPA,PER_J,WALL,SEC

OUT = PRIOR.parent/'earth-exchange-262'
OUT.mkdir(exist_ok=True)
C = mf.CMB_RADIUS_M
LIMIT = R-C
CUT,BASE = 300.e3,2800.e3
UNIT = PER_J*1.e12*SEC     # reference thermal kg per TW Myr at the CMB


def wall_volume(dt):
    # Unit step at r=C produces C/r erfc((r-C)/sqrt(4*k*t)).
    a = np.sqrt(4*KAPPA*dt)
    return 4*np.pi*C*(C*a/np.sqrt(np.pi)+a*a/4)


def inject(rng,n,dt):
    # Radial PDF proportional to (C+y) erfc(y/a). Sample erfc(s) and
    # s erfc(s) by integrating over s < sqrt(Gamma).
    a = np.sqrt(4*KAPPA*dt)
    second = rng.random(n)<a/(4*C/np.sqrt(np.pi)+a)
    y = a*np.sqrt(rng.gamma(1.+.5*second))*rng.random(n)**(1./(1+second))
    j = np.arange(n)
    z = (j+.5)*2/n-1
    h = np.sqrt(1.-z*z)
    phi = np.pi*(3-np.sqrt(5))*j
    p = np.stack([h*np.cos(phi),h*np.sin(phi),z],axis=1)
    q,_ = np.linalg.qr(rng.normal(size=(3,3)))
    return p@q,LIMIT-y


def diffuse(rng,p,z,dt):
    # Multiply the 3D radial heat equation by r to obtain the line heat
    # equation. Ratio of killed and free kernels gives the Brownian
    # bridge survival probability. The image at -r underflows for dt<=1.
    delta = KAPPA*dt
    moved = p*(R-z)[:,None]+rng.normal(size=p.shape)*np.sqrt(2*delta)[:,None]
    r = np.linalg.norm(moved,axis=1)
    gap = r-C
    prob = np.exp(-(LIMIT-z)*np.maximum(gap,0.)/delta)
    return moved/r[:,None],LIMIT-abs(gap),rng.random(len(z))<prob


class Grid:
    def __init__(self,n=9,law='open',profile='sh08'):
        self.width = (LIMIT-BASE)/n
        self.r = np.r_[RADII[:-1],R-BASE-self.width*(np.arange(n)+.5)]
        self.z = R-self.r
        self.factor = mf.thermo_ratio(self.z/1000)
        self.k = kernels(profile,tuple(self.r))[int(law=='partial')]
        self.op = Interior(self.k)

    def index(self,z):
        j = np.where(z<BASE,(z-CUT)/mf.LAYER_M,50+(z-BASE)/self.width)
        return np.minimum(j.astype(int),len(self.r)-1)

    def loads(self,p,z,m):
        idx = np.flatnonzero((z>=CUT)&(m!=0.))
        bins = self.index(z[idx])
        order = np.argsort(bins,kind='stable')
        end = np.r_[0,np.bincount(bins,minlength=len(self.r)).cumsum()]
        out = np.zeros((len(self.r),528),complex)
        for j,(a,b) in enumerate(zip(end,end[1:])):
            if b>a:
                ii = idx[order[a:b]]
                w = m[ii]*self.factor[j]/self.r[j]**2
                if j==len(self.r)-1:
                    # Fraction at the wall is compensated at the same radius.
                    w *= np.minimum(1.,(LIMIT-z[ii])/(.5*self.width))
                out[j] = mf.point_alm(p[ii],w,31)
        return out

    def advect(self,x,pos,z,dt):
        c = self.op.coefficients(x)
        # Pass equivalent bin centers to the solver's angular transform.
        bins = self.index(z)
        u,v = self.op.velocity(c,pos,CUT+(bins+.5)*mf.LAYER_M,CUT)
        radial = u*dt*1.e6
        gap = LIMIT-z
        h = self.width/2
        # Integrate dy/dt = u min(y/h,1) in the last half cell.
        y = gap+radial
        inward = (y<h)&(radial<0.)
        y[inward] = np.minimum(gap[inward],h)*np.exp(
            (radial[inward]+np.maximum(0.,gap[inward]-h))/h)
        outward = (gap<h)&(radial>0.)
        d = radial[outward]
        until = h*np.log(h/gap[outward])
        y[outward] = gap[outward]*np.exp(np.minimum(d,until)/h)+np.maximum(d-until,0.)
        arc = v*(dt*1.e6/(R-z))[:,None]
        angle = np.linalg.norm(arc,axis=1)[:,None]
        assert y.min()>0 and np.isfinite(y).all()
        return np.cos(angle)*pos+np.sinc(angle/np.pi)*arc,LIMIT-y


def test():
    rng = np.random.default_rng(262)
    n = 300000
    p,z = inject(rng,n,1.)
    _,_,hit = diffuse(rng,p,z,np.ones(n))
    # Two Dirichlet steps must give the integrated two-step solution.
    ratio = wall_volume(2.)/wall_volume(1.)
    assert abs(2-hit.mean()-ratio)<.004
    print('survival',1-hit.mean(),ratio-1,'TW per step',wall_volume(1)*WALL/UNIT)
    g = Grid()
    np.testing.assert_array_equal(g.index(g.z),np.arange(len(g.r)))
    a,b = g.advect(np.zeros((len(g.r),528),complex),p[:100],z[:100],np.ones(100))
    np.testing.assert_allclose(a,p[:100],atol=1.e-12)
    np.testing.assert_allclose(b,z[:100],atol=1.e-7)


if __name__=='__main__':
    test()
