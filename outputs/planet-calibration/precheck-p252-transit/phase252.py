"""Thermal post-spinel equilibrium probe. Uses no geography or plate identities."""
import numpy as np
from boundary252 import B, R, DRHO, mf, finish
from flow245 import adjoint
from occupancy252 import Capacity

RHO = mf.prem_lower_mantle_density(670.)
PER_K = RHO*mf.ALPHA_UM[-1][1]/mf.thermo_ratio(660.)


def shift(cold,linear=False):
    # Pressure excess in Pa, integrated from the ambient reference along
    # a piecewise linear Clapeyron slope. Positive displacement is upward.
    d = cold if linear else np.minimum(cold,350.)
    return -2.e6*d*(1. if linear else 1.-d/700.)/(RHO*mf.G)


class Phase:
    def __init__(self,g,mode):
        self.g = g
        self.linear = mode=='linear'
        assert mode in ('linear','phase','broad','spread')
        width = 100.e3 if mode=='broad' else 50.e3
        self.lo,self.hi = B-width/2,B+width/2
        top = np.minimum(g.faces[:-1],self.hi)
        base = np.maximum(g.faces[1:],self.lo)
        self.weights = (top**3-base**3).clip(min=0)/(self.hi**3-self.lo**3)
        np.testing.assert_allclose(self.weights.sum(),1.)
        self.vol = (self.hi**3-self.lo**3)/3.*g.area
        self.capacity = Capacity(g,self.vol) if mode=='spread' else None
        self.rows = []

    def pending(self,e,t):
        # Use exact positions of not-yet-admitted parcels, before radial
        # binning. Same time and membership as Path.upper.
        j = (e.confirm>t)&(e.when<t)
        p,z = e.position(j,e.v[j]*(e.birth[j]-t),t)
        r = R-z*1.e3
        keep = (r>self.lo)&(r<=self.hi)
        mass = np.zeros(self.g.shape[1:])
        bins = self.g.bin(p[keep])
        np.add.at(mass,bins,e.d['mass'][j][keep])
        self.moved = 0.
        if self.capacity:
            vol = np.zeros_like(mass)
            np.add.at(vol,bins,e.d['area'][j][keep]*95000.)
            mass,moved = self.capacity.spread(mass,vol)
            self.moved = moved/max(vol.sum(),1.)
        self.upper = mass/self.vol

    def load(self,c,l,t):
        g = self.g
        cold = (np.einsum('k,kij->ij',self.weights,c)+self.upper)/PER_K
        assert cold.min()>=0.
        up = shift(cold,self.linear)
        weighted = up*g.area
        area = (g.area*(cold>350.)).sum()/(4*np.pi)
        self.rows.append(dict(t=t,max_K=cold.max(),outside=area,moved=self.moved,
                              mean_m=weighted.sum()/(4*np.pi),min_m=up.min()))
        sheet = DRHO*(weighted-weighted.sum()*g.area/(4*np.pi))
        s = adjoint(sheet,l)
        s[0] = 0.
        return s


if __name__=='__main__':
    np.testing.assert_allclose(-shift(np.array([0,175,350,450]))*RHO*mf.G/1.e6,[0,262.5,350,350])
    np.testing.assert_allclose(-shift(350.,True)*RHO*mf.G/1.e6,700.)
    print('rho, kg/m3/K and maximum thermal depression in metres',RHO,PER_K,-shift(350.))
