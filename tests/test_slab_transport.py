"""Slabs released into the computed mantle flow (pass 261)."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import mantle_flow as mf
from planet_tectonics.mantle import PARAMS
from planet_tectonics.slab_transport import Interior, YEAR

R = 6371.e3
CUT = 300.e3


def parcel(speed=.1, born=0.):
    r = mf.SlabRecord(90.)
    r.deposit(np.array([[1.,0.,0.]]),np.array([[0.,1.,0.]]),np.array([1.e18]),np.array([speed]),born)
    return r


@pytest.fixture(scope='module')
def interior():
    f = mf.MantleFlow(CubeSphere(8),dict(PARAMS,flow_lmax=5,slab_transport='stokes'))
    return f.interior


@pytest.mark.parametrize('law', ['open','partial'])
def test_work_and_power_pairing(law):
    # Compare with a separate direct propagation from the core, using
    # the surface solver's CMB stress and a single constant viscosity.
    radii = mf.load_radii(R,CUT)
    k = mf.FlowKernels(R,radii,np.array([mf.CMB_RADIUS_M/R]),np.array([1.e21]),5,interface=law)
    op = Interior(k)
    rng = np.random.default_rng(261)
    r = mf.SlabRecord()
    p = rng.normal(size=(60,3))
    p /= np.linalg.norm(p,axis=1)[:,None]
    r.deposit(p,0*p,rng.uniform(1.e16,1.e18,len(p)),np.zeros(len(p)),0.)
    r.z = rng.uniform(660.e3,2800.e3,r.size)
    f = mf.thermo_ratio((R-radii)/1.e3)
    x = r.layer_loads(CUT,len(radii),R,5,factor=f)
    coeff = op.coefficients(x)
    u,v = op.velocity(coeff,p,r.z,CUT)
    layer = ((r.z-CUT)//mf.LAYER_M).astype(int)
    power = -mf.G*((r.mass*f[layer])@u)/YEAR
    weights = np.where(mf.alm_m(5)==0,1.,2.)
    work = -mf.G*((coeff[:,0]*x.conj()).real@weights)@radii**2/YEAR
    assert power>0.
    np.testing.assert_allclose(work,power,rtol=1.e-8)
    np.testing.assert_allclose((p*v).sum(1),0.,atol=1.e-12)
    # Shoot upward from the known no-penetration, no-shear core.
    # Solve only for core tangent speed using surface no-penetration.
    for l in (1,3,5):
        j = 28
        core = np.array([0.,0.,k.KC[l,j]*k.c*mf.G/mf.ETA0,0.])
        jumps = [(radii[j],1.)]
        if law=='partial':
            jumps.append((k.transition,k.interface_load[l,j]))
        def state(radius):
            y = mf.propagator_rk4(l,1.,np.log(radius/k.c),n=300)
            base = y@core
            for a,amp in jumps:
                if a<radius:
                    base += mf.propagator_rk4(l,1.,np.log(radius/a),n=300)[:,2]*a*mf.G/mf.ETA0*amp
            return base,y[:,1]
        a,b = state(R)
        speed = -a[0]/b[0]
        for i in (0,10,28,40):
            a,b = state(radii[i])
            np.testing.assert_allclose(op.response[l,i,:,j]*YEAR,(a+b*speed)[:2]*YEAR,atol=1.e-14,rtol=1.e-6)


def test_delayed_arrival_and_return_are_not_reburied(interior,monkeypatch):
    r = parcel(born=-8.)
    def up(coeff,pos,depth,cut):
        return np.full(len(pos),.01),np.zeros_like(pos)
    monkeypatch.setattr(interior,'velocity',up)
    # 6.6 Myr along dip followed by 1.4 Myr of rising.
    interior.advance(r,CUT,None,1.,0.)
    np.testing.assert_allclose(r.z,646.e3)
    assert r.released[0]
    r.deposit(r.pos,r.dirn,r.mass,r.speed,0.)
    interior.advance(r,CUT,None,1.,1.)
    np.testing.assert_allclose(r.z,[636.e3,100.e3])
    np.testing.assert_array_equal(r.released,[True,False])
    r.z[0] = CUT+100.
    interior.advance(r,CUT,None,1.,2.)
    assert r.size==1 and not r.released[0] and r.exited_kg==1.e18
    assert r.total_mass()+r.exited_kg==r.deposited_kg


def test_tangent_rotation_and_exit(interior,monkeypatch):
    r = parcel()
    r.z[:] = 1.e6
    def move(coeff,pos,depth,cut):
        return np.full(len(pos),-.02),np.array([[0.,.03,0.]])
    monkeypatch.setattr(interior,'velocity',move)
    interior.advance(r,CUT,None,1.,None)
    a = 30000/(R-1.e6)
    np.testing.assert_allclose(r.pos[0],[np.cos(a),np.sin(a),0.])
    np.testing.assert_allclose(r.z,1020.e3)
    r.z[:] = mf.Z_EXIT_M-100.
    interior.advance(r,CUT,None,1.,None)
    assert r.size==0 and r.released.size==0 and r.exited_kg==r.deposited_kg


def test_merge_preserves_release_and_attached_material(interior,monkeypatch):
    r = parcel(speed=0.)
    r.deposit(r.pos,r.dirn,r.mass,r.speed,0.)
    r.deposit(r.pos[:1],r.dirn[:1],r.mass[:1],r.speed[:1],0.)
    r.z[:] = [635.e3,630.e3,630.e3]
    r.released = np.array([True,True,False])
    monkeypatch.setattr(interior,'velocity',lambda c,p,z,cut:(0*z,0*p))
    interior.advance(r,CUT,None,1.,None)
    r.merge(CubeSphere(8),CUT)
    np.testing.assert_array_equal(r.released,[False,True])
    np.testing.assert_allclose(r.z,[630.e3,632.5e3])
    assert r.total_mass()==r.deposited_kg
    with pytest.raises(ValueError,match='advance_record'):
        r.advance(1.,R)


def test_unknown_transport_rejected():
    with pytest.raises(ValueError,match='slab_transport'):
        mf.MantleFlow(CubeSphere(8),dict(PARAMS,flow_lmax=2,slab_transport='bad'))


def test_multi_year_step_and_surface_scaling():
    # A high closing speed releases the first slab partway through the
    # integration. The measured surface display must never drive transport.
    g = CubeSphere(8)
    runs = []
    for mode,steps in [('flow',1),('measured',4)]:
        flow = mf.MantleFlow(g,dict(PARAMS,flow_lmax=5,slab_transport='stokes',flow_power=mode))
        flow.record = parcel(.3)
        for i in range(steps):
            flow.advance_record(4./steps,arrival=(i+1)*4./steps)
            flow.update()
        assert flow.record.z[0]>mf.Z_660_M
        runs.append(flow)
    np.testing.assert_array_equal(runs[0].record.z,runs[1].record.z)
    np.testing.assert_array_equal(runs[0].record.pos,runs[1].record.pos)
    np.testing.assert_array_equal(runs[0].V,runs[1].V)
