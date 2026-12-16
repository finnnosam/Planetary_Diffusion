"""Pressure response of the optional 660 km interface, independent of land targets."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import mantle_flow as mf
from planet_tectonics.plates import PlateSim

R = 6371e3
B = R-mf.Z_660_M
C = mf.CMB_RADIUS_M
BASE = np.array([C/R,B/R])
ETA = np.array([25e21,1e21])
RADII = R-1e3*np.array([350.,660.,1100.,2200.])


def direct(degree, ri, closed):
    """Solve for CMB state and the unknown reaction simultaneously by shooting.
    Use RK4 independently of the production eigenvalue propagators."""
    # Each column follows one initial condition, load, or reaction.
    X = np.zeros((4,4))
    X[1,0] = X[2,1] = 1.
    r = C
    for top in sorted({ri,B,R}):
        X = mf.propagator_rk4(degree,25. if top<=B else 1.,np.log(top/r),n=200)@X
        r = top
        if r==ri:
            X[2,3] += r*mf.G/mf.ETA0
        if r==B:
            X[2,2] += r*mf.G/mf.ETA0
            interface = X[0].copy()
    equations = np.stack([X[0],X[3],interface if closed else [0.,0.,1.,0.]])
    a = np.linalg.solve(equations[:,:3],-equations[:,3])
    surface = X@np.r_[a,1.]
    return np.array([-surface[2]*mf.ETA0/R/mf.G,surface[1],a[1]*mf.ETA0/C/mf.G,a[2]])


def test_partial_exchange_equals_independent_open_and_layered_solves():
    k = mf.FlowKernels(R,RADII,BASE,ETA,8,interface='partial')
    for l in (1,2,8):
        for j,ri in enumerate(RADII):
            expected = (direct(l,ri,False)+2*direct(l,ri,True))/3
            got = np.array([m[l,j] for m in (k.KH,k.KV,k.KC,k.interface_load)])
            # Resolve velocity in m/yr so the absolute tolerance also tests that component.
            scale = np.array([1.,3.15576e7,1.,1.])
            np.testing.assert_allclose(got*scale,expected*scale,rtol=2e-6,atol=2e-10)


def test_sheet_enters_gravity_with_its_own_radius():
    plain = mf.FlowKernels(R,np.r_[RADII,B],BASE,ETA,12)
    partial = mf.FlowKernels(R,RADII,BASE,ETA,12,interface='partial')
    np.testing.assert_allclose(partial.interface_load[1:,1],-2/3)
    assert np.all(partial.interface_load[0]==0)
    for coupled in (False,True):
        for actual,base in zip(partial.geoid_kernels(coupled,3300.),plain.geoid_kernels(coupled,3300.)):
            np.testing.assert_allclose(actual,base[:,:-1]+base[:,[-1]]*partial.interface_load,
                                       rtol=1e-9,atol=1e-13)
    # Shallow and deep loads have distinct responses. This is not a scalar power correction.
    assert abs(partial.KH[2,0]/plain.KH[2,0]-partial.KH[2,3]/plain.KH[2,3])>.1
    with pytest.raises(ValueError,match='interface'):
        mf.FlowKernels(R,RADII,BASE,ETA,12,interface='other')


def test_solver_passes_interface_to_both_unscaled_fields():
    sim = PlateSim(CubeSphere(12),seed=3,params=dict(mantle_interface='partial',flow_power='physical',
                                                    threads=1))
    f = sim.mantle.flow
    assert f.kernels.interface_load is not None and f.target_power is None
    r = f.record
    r.deposit(np.array([[1.,0.,0.]]),np.array([[0.,1.,0.]]),np.array([1.e18]),np.array([.05]),-10.)
    r.z[:] = 905e3
    f.update()
    h,v = f.H.copy(),f.V.copy()
    assert np.linalg.norm(h)>0 and np.linalg.norm(v)>0
    r.mass *= 2
    f.update()
    np.testing.assert_allclose(f.H,2*h,rtol=1.e-10,atol=1.e-10)
    np.testing.assert_allclose(f.V,2*v,rtol=1.e-10,atol=1.e-18)
    assert r.mass[0]==2.e18 and r.z[0]==905e3
