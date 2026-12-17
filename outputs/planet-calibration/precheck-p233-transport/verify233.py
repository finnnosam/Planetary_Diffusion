"""Crossings inside a step, elapsed time, conservation, and velocity interpolation."""
import numpy as np

from run233 import ADVANCE, mf, step, OUT
from drift233 import horizontal, levels
from budget232 import kernels, R
from fixed230 import lower_mantle_depth


def parcels():
    r = mf.SlabRecord()
    r.deposit(np.tile([1.,0.,0.],(5,1)),np.tile([0.,1.,0.],(5,1)),np.arange(1.,6.),
              np.array([0.,1.,1.,0.,0.])/r.sd,-2.)
    r.z[:] = [0.,0.,160e3,1300e3,2849e3]
    return r


def test_clock():
    r,s = parcels(),parcels()
    ADVANCE(s,1.,R,arrival=0.)
    crossings = []
    step(r,1.,R,0.,False,crossings)
    for k in vars(r):
        np.testing.assert_array_equal(vars(r)[k],vars(s)[k])
    np.testing.assert_allclose(crossings[0][:,0],[1.34,.5])
    np.testing.assert_allclose(crossings[0][:,4:],r.pos[1:3])
    r = parcels()
    step(r,1.,R,0.,True,None)
    target = lower_mantle_depth(np.array([660e3,660e3,1300e3]),np.array([1.34e6,.5e6,1e6]))
    np.testing.assert_allclose(r.z,np.r_[0.,target])
    assert r.total_mass()==10 and r.exited_kg==5 and r.v_lm==.012
    z = np.array([660e3,850e3,1300e3,1500e3,1890e3])
    np.testing.assert_allclose(lower_mantle_depth(z,np.full(5,120e6)),
                               lower_mantle_depth(lower_mantle_depth(z,np.full(5,60e6)),np.full(5,60e6)))


def verify(fine=False):
    test_clock()
    with np.load(OUT/'control/085.npz') as d:
        k = kernels(tuple(d['radii']))[1]
        loads = d['loads'][:,mf.alm_l(31)<=8]
    d = levels(k,fine)
    radii = R-np.sort(np.r_[d,.5*(d[:-1]+d[1:])])
    v = horizontal(k,radii,8)
    pots = np.einsum('ijk,kj->ij',v[:,mf.alm_l(8)],loads)
    def rms(p):
        return np.sqrt(np.mean([mf.gradient_power(a,8) for a in p]))
    ref = pots[1::2]
    diff = ref-.5*(pots[:-1:2]+pots[2::2])
    z = (R-radii[1::2])/1e3
    for region in (z>0,z<1000,(z>=1000)&(z<1700),z>=1700):
        print(z[region].min(),z[region].max(),'relative RMS',rms(diff[region])/rms(ref[region]),
              'error mm/yr',1000*rms(diff[region]))
    print('Largest error at km',z[np.argmax([mf.gradient_power(a,8) for a in diff])])
    return rms(diff)/rms(ref)


if __name__=='__main__':
    if verify()>=.01:
        print('Warning: interpolation misses the 1% whole-mantle precision goal.')
    assert verify(True)<.01
