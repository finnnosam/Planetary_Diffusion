"""Pass 77 (journal 101): collision_lithosphere 'thicken', the lithosphere thickening with collisional crust."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P
from planet_tectonics.composition import _collision_roots
from planet_tectonics.lithosphere import frame, thickened_therm, thickness_km
from planet_tectonics.plate import Plate


def test_default_is_thicken():
    # adopted in pass 79 (journal 103, Collision Lithosphere Sweep)
    assert P.PARAMS['collision_lithosphere'] == 'thicken'


def test_pure_shear_thickens_L_by_the_crust_factor():
    p = P.PARAMS
    t = -10.
    therm = np.array([t-1000., t-0., t-500., np.nan, t-2000.])
    thick = np.array([40e3, 40e3, 35e3, 40e3, 40e3])
    gain = np.array([10e3, 8e3, 0., 5e3, -1e3])
    new, m = thickened_therm(therm, thick, gain, t, p)
    assert list(m) == [True, True, False, False, False]
    for i in (0, 1):
        f = (thick[i]+gain[i])/thick[i]
        assert abs(thickness_km(t-new[i], p)-thickness_km(t-therm[i], p)*f) < 1e-9
    assert new[2] == therm[2] and np.isnan(new[3]) and new[4] == therm[4]


def test_bounded_by_the_stable_root_no_ratchet():
    # collision volume step after step on a column the crust does not keep: L stops at the frame's top
    p = P.PARAMS
    t, therm = 0., np.array([-1500.])
    for _ in range(400):
        therm, m = thickened_therm(therm, np.array([55e3]), np.array([1e3]), t, p)
    assert abs(thickness_km(t-therm[0], p)-frame(p)[2]) < 1e-6
    # a node already past the bound keeps its L (the start's oldest cratons)
    old = np.array([-4000.])
    pa = {**p, 'lith_frame': 'artemieva'}                 # Artemieva's line rises past its bound (4 Ga: 253.6 km)
    new, _ = thickened_therm(old, np.array([40e3]), np.array([4e3]), 0., pa)
    assert new[0] == old[0]
    new, _ = thickened_therm(old, np.array([40e3]), np.array([4e3]), 0., p)   # 'lamb': flat at its top past 3.6 Ga
    assert abs(thickness_km(-new, p)[0]-thickness_km(-old, p)[0]) < 1e-9


def test_thicken_resets_only_the_arc_belt():
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={'collision_lithosphere': 'thicken', 'threads': 1})
    sim.state()
    cont = sim.world['cont']
    collided = cont.copy()
    sim.belt = np.zeros(g.size, bool); sim.belt[np.flatnonzero(cont)[:5]] = True
    r = sim._thermal_resets(collided)
    assert r.sum() == 5 and np.all(r == (sim.belt & cont))
    sim.p = {**sim.p, 'collision_lithosphere': 'material'}
    np.testing.assert_array_equal(sim._thermal_resets(collided), r)
    sim.p = {**sim.p, 'collision_lithosphere': 'reset'}
    assert sim._thermal_resets(collided).sum() >= cont.sum()


def test_collision_roots_use_the_accepted_volume_and_honor_resets():
    p = dict(P.PARAMS, collision_lithosphere='material')
    t = -20.
    pl = Plate(1, 6, [0., 0., 1.], 0.)
    pl.mask[:5] = True
    pl.cont[:] = True
    pl.cont[4] = False
    # Two cells with unequal area read plate site 0. Site 1 also has
    # a thermal reset. Site 2 has no surviving pre-collision substrate.
    pl.thick[:] = [44000., 44000., 1200., 40000., 8000., 41000.]
    sites = np.array([0, 0, 1, 2, 4, 5])
    volume = np.array([3000., 5000., 4000., 1200., 1500., 1000.])
    area = np.array([2., 1., 1., 1., 1., 1.])
    for order in (slice(None), slice(None, None, -1)):
        pl.therm[:] = t-900.
        gain = np.bincount(sites[order], weights=volume[order], minlength=6)/area
        _collision_roots(pl, gain, np.array([1, 1]), t, p)
        L = thickness_km(t-pl.therm.astype(float), p)
        np.testing.assert_allclose(L[0], 1.1*thickness_km(900., p), atol=1e-5)
        np.testing.assert_array_equal(pl.therm[1:], [t, t-900, t-900, t-900, t-900])


def test_a_small_positive_credit_cannot_thin_a_thin_root():
    p = dict(P.PARAMS, collision_lithosphere='material')
    pl = Plate(1, 2, [0., 0., 1.], 0.)
    pl.mask[:] = pl.cont[:] = True
    pl.thick[:] = [550., 550.]
    pl.therm[:] = -900.
    _collision_roots(pl, np.array([50., 600.]), np.array([], dtype=int), 0., p)
    L = thickness_km(-pl.therm.astype(float), p)
    np.testing.assert_allclose(L, thickness_km(900., p)*np.array([1.1, 1.]), atol=1e-5)


def test_collision_roots_leave_the_pre_credit_surface_alone():
    g = CubeSphere(24)
    sim = P.PlateSim(g, seed=5, params={'collision_lithosphere': 'material', 'threads': 1})
    update = sim._update_rasters
    snapshots = []

    def observe(*args, **kwargs):
        prior = sim.world['therm'].copy()
        before = sim.tectonic
        update(*args, **kwargs)
        reset = sim._thermal_resets(sim.collided)
        np.testing.assert_array_equal(sim.world['therm'], np.where(reset, sim.t, prior))
        snapshots.append(np.any(sim.tectonic != before))

    sim._update_rasters = observe
    for _ in range(35):
        sim.step()
        if snapshots[-1]:
            break
    assert any(snapshots), 'expected at least one collision credit'


def test_thicken_runs_and_keeps_thick_crust_on_thicker_lithosphere():
    g = CubeSphere(48)
    out = {}
    for rule in ('reset', 'thicken'):
        sim = P.PlateSim(g, seed=5, params={'collision_lithosphere': rule, 'threads': 1})
        sim.state()
        for _ in range(40):
            sim.step()
            st = sim.state()
        out[rule] = st
    def L_thick(st):
        T = st['crust_thickness_m']; m = st['continental'] & (T > 42e3) & np.isfinite(st['lithosphere_age_myr'])
        return thickness_km(st['lithosphere_age_myr'][m], P.PARAMS).mean() if m.any() else np.nan
    assert L_thick(out['thicken']) > L_thick(out['reset'])
    L = thickness_km(out['thicken']['lithosphere_age_myr'], P.PARAMS)
    assert np.nanmax(L) <= frame(P.PARAMS)[2]+.04*40+1e-6 and np.all(np.isfinite(out['thicken']['elevation_m']))
