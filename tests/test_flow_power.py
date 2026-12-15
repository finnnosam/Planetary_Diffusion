"""flow_power (ninety-ninth pass, journal 132): D's slab-flow pattern at Earth's measured power per degree."""
import numpy as np
import pytest

from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import mantle_flow as mf
from planet_tectonics import plates as P
from planet_tectonics.mantle import measured_power_air_m2

pytestmark = pytest.mark.skipif(not (DATA/'mantle'/'visc.sh08').exists(), reason='data/mantle/visc.sh08 missing')

FLOW_P = {'rho_mantle': 3300., 'flow_lmax': 31, 'flow_z_cut_km': 300., 'slab_dip_deg': 58., 'lm_sink_mm_yr': 12.,
          'viscosity_file': None, 'threads': 1, 'slab_alpha': 'thermo'}


def _fill(fl, g, seed=2):
    """A few trench segments' parcels, advanced until most lie below the cut."""
    rng = np.random.default_rng(seed)
    for k in range(6):
        I = rng.choice(g.size, 40, replace=False)
        d = np.cross(g.xyz[I], rng.normal(size=3)); d /= np.linalg.norm(d, axis=1)[:, None]
        fl.record.deposit(g.xyz[I], d, np.full(40, 1e16), np.full(40, .05), -100.+k)
        fl.record.advance(5., g.radius)
    fl.record.advance(30., g.radius)
    fl.record.merge(g, fl.z_cut)


def _pair():
    g = CubeSphere(24)
    a = mf.MantleFlow(g, {**FLOW_P, 'flow_power': 'flow'})
    b = mf.MantleFlow(g, {**FLOW_P, 'flow_power': 'measured'})
    _fill(a, g); _fill(b, g)
    a.update(); b.update()
    return g, a, b


def test_measured_power_takes_earths_power_per_degree_and_keeps_the_pattern():
    g, a, b = _pair()
    lm = a.lmax
    assert np.allclose(a.raw_power, b.raw_power, rtol=1e-12)          # the same record, the same flow
    pw = mf.spectrum(b.H, lm)*4*np.pi
    target = measured_power_air_m2()
    assert (a.raw_power[1:31] > 0).all()
    assert np.allclose(pw[1:31], target[1:31], rtol=1e-9)              # Earth's power per degree, l 1..30
    assert pw[0] == 0. and pw[31] == 0.                                # no degree 0; none beyond the measurement
    L = mf.alm_l(lm)
    for l in (1, 2, 5, 17, 30):                                        # the shape within each degree is the flow's
        ha, hb = a.H[L == l], b.H[L == l]
        assert np.allclose(hb/np.abs(hb).max(), ha/np.abs(ha).max(), atol=1e-12)
    rms = np.sqrt(np.mean(b.h_air**2))                                 # 0.41 km air-loaded (mantle.py's header)
    assert 300. < rms < 520.
    assert np.allclose(a.V, b.V)                                       # the surface velocity is the flow's own


def test_lows_stay_over_the_slabs():
    g, a, b = _pair()
    rec = b.record
    deep = rec.z >= b.z_cut
    near = np.zeros(g.size)
    from planet_grid import fields
    np.add.at(near, fields.nearest_nodes(g, rec.pos[deep]), rec.mass[deep])
    # the field under the record's mass is below its mean in both, and the two fields are positively correlated
    w = near/near.sum()
    assert (w*a.h_air).sum() < a.h_air.mean() and (w*b.h_air).sum() < b.h_air.mean()
    assert np.corrcoef(a.h_air, b.h_air)[0, 1] > .3


def test_an_empty_record_gives_no_field_and_bad_values_raise():
    g = CubeSphere(24)
    b = mf.MantleFlow(g, {**FLOW_P, 'flow_power': 'measured'})
    b.update()
    assert not np.any(b.H) and not np.any(b.h_air)
    with pytest.raises(ValueError):
        mf.MantleFlow(g, {**FLOW_P, 'flow_power': 'scaled'})


@pytest.mark.parametrize('share', ['all', 'earth_corr'])
def test_bounded_response_is_linear_for_weak_loads_and_never_boosts_power(share):
    g = CubeSphere(24)
    fl = mf.MantleFlow(g, dict(FLOW_P, flow_power='bounded', flow_placed=share))
    fl.update()
    assert not np.any(fl.h_air) and not np.any(fl.placed_velocity())
    _fill(fl, g)
    mass = fl.record.mass.copy()
    degrees = mf.alm_l(fl.lmax)
    for factor in (1.e-6, 2.e-6, 1.e6, 1.e-6):
        fl.record.mass = mass*factor
        fl.update()
        power = mf.spectrum(fl.H, fl.lmax)*4*np.pi
        np.testing.assert_allclose(power, np.minimum(fl.raw_power, fl.target_power), rtol=1e-12)
        assert np.all((fl.scale >= 0.) & (fl.scale <= 1.))
        assert not np.any(fl.scale[fl.target_power == 0.])
        v = fl.placed_velocity()
        np.testing.assert_array_equal(v, mf.gradient(fl.V*fl.scale[degrees], fl.lmax, g.xyz))
        if factor == 1.e-6:
            assert np.all(fl.scale[fl.target_power > 0.] == 1.)
            assert np.any(fl.h_air) and np.any(v)
            weak_h, weak_v = fl.h_air.copy(), v.copy()
        elif factor == 2.e-6:
            np.testing.assert_allclose(fl.h_air, 2*weak_h, rtol=1.e-10)
            np.testing.assert_allclose(v, 2*weak_v, rtol=1.e-10)
        else:
            np.testing.assert_allclose(power, fl.target_power, rtol=1.e-12)


def test_bounded_keeps_raw_solve_and_matches_measured_on_strong_degrees():
    g = CubeSphere(24)
    p = dict(FLOW_P, flow_placed='earth_corr')
    a, b = (mf.MantleFlow(g, dict(p, flow_power=k)) for k in ('measured', 'bounded'))
    _fill(a, g)
    b.record = a.record
    a.record.mass *= 100
    a.update()
    b.update()
    np.testing.assert_array_equal(a.raw_power, b.raw_power)
    np.testing.assert_array_equal(a.V, b.V)
    np.testing.assert_array_equal(b.scale, np.minimum(a.scale, 1.))
    assert np.any(b.scale == 1.) and np.any((b.scale > 0.) & (b.scale < 1.))
    strong = a.scale[mf.alm_l(a.lmax)] < 1.
    np.testing.assert_array_equal(a.H[strong], b.H[strong])


def test_default_is_the_placed_field_and_a_measured_run_saves_the_raw_power():
    # adopted 21 Nov (the hundredth pass, journal 134: the Placed Field Sweep)
    assert P.PARAMS['flow_power'] == 'measured'
    g = CubeSphere(24)
    s = P.PlateSim(g, seed=3, params={'water_volume_km3': None, 'erosion': False, 'threads': 1,
                                      'flow_power': 'measured'})
    for _ in range(3):
        s.step()
    st = s.state()
    assert st['flow_power_raw_m2'].shape == (s.mantle.flow.lmax+1,)
    d = P.PlateSim(g, seed=3, params={'water_volume_km3': None, 'erosion': False, 'threads': 1,
                                      'flow_power': 'flow'})
    d.step()
    assert 'flow_power_raw_m2' not in d.state()
