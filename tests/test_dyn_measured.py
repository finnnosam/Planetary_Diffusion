"""Measured slab power, generic spectrum synthesis and mantle water loading."""
import numpy as np
import pytest

from planet_grid import fields
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import mantle as M
from planet_tectonics import plates as P

VD = DATA/'mantle'/'vd2020_sph_coeff_high_accuracy_spot.dat'


def test_m1_the_table_is_the_published_coefficients():
    """VD2020_POWER_KM2 = sum over m of (mean^2 + standard error^2) of the published coefficients, l = 1 .. 30."""
    if not VD.exists():
        pytest.skip('data/mantle/vd2020_sph_coeff_high_accuracy_spot.dat missing')
    d = np.loadtxt(VD)
    l = d[:, 0].astype(int)
    p = np.array([(d[l == k, 2]**2+d[l == k, 3]**2).sum() for k in range(1, 31)])
    assert l.max() == 30 and len(l) == 31**2-1
    assert np.allclose(p, M.VD2020_POWER_KM2, atol=6e-5)
    # the published statements: peak at l 2 (likely 0.46-0.76 km^2), ~0.02 at l 30; ~85% in the first 15 degrees
    assert np.argmax(p) == 1 and .46 <= p[1] <= .76 and abs(p[29]-.02) < .005
    assert abs(p[:15].sum()/p.sum()-.86) < .01 and abs(p[:3].sum()/p.sum()-.287) < .005


def test_m2_spectrum_field_has_the_requested_power():
    g = CubeSphere(48)
    w = g.area/g.area.sum()
    pw = np.zeros(31); pw[5] = 4*np.pi            # one degree, mean square 1
    rng = np.random.default_rng(0)
    ms = [float((w*fields.spectrum_field(g.xyz, pw, rng)**2).sum()) for _ in range(200)]
    assert abs(np.mean(ms)-1) < .05               # chi-square with 11 dof: the mean of 200 is within ~2%
    pw = M.measured_power_air_m2()
    ms = [float((w*fields.spectrum_field(g.xyz, pw, rng)**2).sum()) for _ in range(200)]
    want = pw.sum()/(4*np.pi)                      # (405 m)^2
    assert abs(np.sqrt(want)-405.4) < 1 and abs(np.mean(ms)/want-1) < .06
    f = fields.spectrum_field(g.xyz, pw, rng)
    assert abs((w*f).sum()) < 1e-3*np.sqrt(want)   # no degree 0 (to the cube cells' quadrature)


def test_slab_water_loading_excludes_swells():
    g = CubeSphere(24)
    m = M.Mantle(g, np.random.default_rng(3), -100., params={'threads': 1})
    wet = g.xyz[:, 0] > 0
    m.flow.h_air = 100.*g.xyz[:, 1]
    np.testing.assert_allclose(m.topography(-100., wet)-m.swells(-100.),
                               m.flow.h_air*np.where(wet, 3300./2270., 1.), atol=1.e-10)


def test_continuous_mantle_crosses_the_sea_reversibly():
    from planet_tectonics.lithosphere import submerged_increment
    p = P.PARAMS
    k = p['rho_mantle']/(p['rho_mantle']-p['rho_water'])
    z = np.array([-300.*k, -40.*k, 25., 300., 0.])
    air = np.array([100., 100., -100., -100., -50.])
    end = z+submerged_increment(z, air, p)
    np.testing.assert_allclose(end, [-200.*k, 60., -75.*k, 200., -50.*k])
    np.testing.assert_allclose(end+submerged_increment(end, -air, p), z, atol=1e-10)
    # The frozen screening experiment combined the two dry increments in one solve.
    other = np.array([300., -130., 120., -250., 10.])
    np.testing.assert_allclose(end+submerged_increment(end, other, p),
                               z+submerged_increment(z, air+other, p), atol=1e-10)


def test_continuous_mantle_reports_the_increment_and_ignores_last_mask():
    from scripts.preview_surface import FrozenSurface
    p = dict(threads=1, mantle_water_rule='continuous')
    sim = P.PlateSim(CubeSphere(48), seed=3, params=p)
    sim.step()
    sim.z_last[:] = -1000.
    sim.step()
    st = sim.state()
    np.testing.assert_array_equal(sim.dyn.astype(np.float32), st['dynamic_topography_air_m'])
    replay = FrozenSurface(sim.g, st, sim.p)
    replay.baseline(st, sim.loading_sea_level)
    assert np.any(np.abs(st['dynamic_topography_m']-st['dynamic_topography_air_m']) > 1.)
    sim.sea_level = sim.loading_sea_level
    z = sim.elevation()
    sim.dyn = np.zeros(sim.g.size)
    bare, _, level = sim.surface()
    expected = st['elevation_m'].astype(float)+st['sea_level_m']-(bare+level)
    np.testing.assert_allclose(st['dynamic_topography_m'], expected, atol=.003)
    np.testing.assert_array_equal(z.astype(np.float32), st['elevation_m'])
    sim.p['mantle_water_rule'] = 'unknown'
    with pytest.raises(ValueError, match='mantle_water_rule'):
        sim.surface()
