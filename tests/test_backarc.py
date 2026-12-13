"""backarc_extension (ninety-second pass, journal 119): the extensional branch of the upper-plate rate u - rollback.
Volume moves from the back-arc band to the node the arc-forearc block steps onto; the ledgers close; on by default
since pass 93 (journal 122), off books nothing."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P

BASE = {'water_volume_km3': None, 'start_sediment': 'none'}


def test_backarc_default_and_off_books_nothing():
    assert P.PARAMS['backarc_extension'] is True and P.PARAMS['rollback_mm_yr'] == 9.
    sim = P.PlateSim(CubeSphere(48), seed=3, params={**BASE, 'backarc_extension': False})
    for _ in range(6):
        sim.step()
    assert 'backarc' not in sim.ledger and sim.erosion_totals.get('backarc_steps', 0) == 0
    assert sim.erosion_totals['overriding_trench_m'] > 0       # the regime record runs in every run (output only)


def test_backarc_run_moves_volume_and_keeps_the_ledgers():
    # rollback 200 mm/yr: every continental overriding segment extends, so the mechanism acts on the coarse grid
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={**BASE, 'backarc_extension': True, 'rollback_mm_yr': 200.})
    v0 = sim.continental_volume()
    s0 = sim.continental_sediment_volume()
    thin_seen = False
    for _ in range(20):
        sim.step()
        thin_seen |= bool((sim.tectonic < 0).any())
    ET = sim.erosion_totals
    assert ET['backarc_steps'] > 0 and ET['backarc_stretched_m3'] > 0 and thin_seen
    assert sim.ledger['backarc'] > 0 and sim.area_ledger['backarc'] > 0
    # the strips carry what the bands gave (each step's volume is booked once, on the plate raster)
    assert abs(sim.ledger['backarc']-ET['backarc_stretched_m3']) < 2e-2*ET['backarc_stretched_m3']
    assert abs((sim.continental_volume()-v0)-sum(sim.ledger.values())) < 2e-3*v0
    s1 = sim.continental_sediment_volume()
    assert abs((s1-s0)-sum(sim.sed_ledger.values())) < 1e-6*max(s1, 1.)+1e-3


def test_backarc_band_follows_earths_profile():
    # the band weight is Earth's: nothing within 200 km of the trench or beyond 1,500 km
    from planet_tectonics.params import BACKARC_PROFILE_KM, BACKARC_PROFILE_W
    km, w = np.asarray(BACKARC_PROFILE_KM), np.asarray(BACKARC_PROFILE_W)
    assert km[0] == 200. and km[-1] == 1500. and len(km) == len(w)+1 and np.all(w > 0)
    mids = .5*(km[1:]+km[:-1])
    mu = (w*mids).sum()/w.sum()
    assert 700 < mu < 790                                     # excess-weighted mean 745 km (thin_by_trench.txt)


def test_backarc_needs_margin_shortening():
    import pytest
    sim = P.PlateSim(CubeSphere(48), seed=3, params={**BASE, 'backarc_extension': True, 'margin_shortening': False})
    with pytest.raises(ValueError):
        for _ in range(3):
            sim.step()


def test_lallemand_rollback_follows_the_subducting_plate():
    # rollback_rule 'lallemand': the trench rolls back at 14 - 0.24 Vsub mm/yr (SB04); the rule changes the rate only
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={**BASE, 'rollback_rule': 'lallemand'})
    for _ in range(4):
        sim.step()
    src = (sim.btype == P.SUBDUCTION) & ~sim.trench
    idx = np.flatnonzero(src)
    nb = g.nbr[idx]
    other = (nb >= 0) & (sim.owner[np.maximum(nb, 0)] != sim.owner[idx][:, None])
    u, n = sim._trenchward_speed(idx, nb, other)
    r = sim._rollback(idx, nb, other, n)
    assert r.shape == idx.shape and np.isfinite(r).all() and np.ptp(r) > 0
    # one node by hand: the mean landward speed of its oceanic neighbours on other plates
    i = 0
    x = g.xyz[idx[i]]
    js = [j for j, o in zip(nb[i], other[i]) if o and not sim.world['cont'][j]] or [j for j, o in zip(nb[i], other[i]) if o]
    om = {pl.id: pl.omega(g.radius) for pl in sim.plates}
    vs = np.mean([-np.dot(np.cross(om[int(sim.owner[j])], x)*g.radius, n[i]) for j in js])
    assert abs(r[i]-(14e-3-.24*vs)) < 1e-12
    sim.p['rollback_rule'] = 'fixed'
    assert sim._rollback(idx, nb, other, n) == sim.p['rollback_mm_yr']*1e-3


def _front_case(volumes, locations, site_area, policy, *, plates=None, thermal=False, remaining=None):
    """One certain front per segment with one inland donor each."""
    from types import SimpleNamespace
    from planet_tectonics.crust import CrustMixin
    from planet_tectonics.params import SUBDUCTION
    from planet_tectonics.plate import Plate

    count = len(volumes)
    n = 4*count
    seg = np.arange(count)
    band = seg+count
    front = seg+2*count
    dest = np.array(locations)+3*count
    hosts = np.zeros(count, int) if plates is None else np.array(plates)
    area = np.full(n, 1.e10)
    area[3*count:] *= site_area
    nbr = np.zeros((n, 1), int)
    nbr[dest, 0] = seg
    g = SimpleNamespace(size=n, area=area, nbr=nbr)
    ps = [Plate(i, n, [0, 0, 1], 0) for i in range(hosts.max()+1)]
    for p in ps:
        p.mask[:2*count] = p.cont[:2*count] = True
        p.thick[:2*count] = 30000.
    idx = np.tile(np.arange(n), (len(ps), 1))
    idx[hosts, front] = dest
    cont = np.arange(n) < 2*count
    world = dict(cont=cont, therm=np.full(n, -200.), born=np.full(n, -170.), orog=np.full(n, -160.))
    rate, neighbour = np.zeros(n), np.full(n, -1)
    rate[seg] = -.1
    neighbour[seg] = front
    owner = np.zeros(n, int)
    owner[seg] = owner[band] = hosts
    params = dict(P.PARAMS, backarc_strip=policy, dt_myr=1., breakup_thick_m=10000.)
    if not thermal:
        params['lithosphere'] = None
    sim = SimpleNamespace(seed=3, t=-100., g=g, p=params, plates=ps, owner=owner, owner_slot=owner,
        world=world, _claim_idx=idx, btype=np.full(n, SUBDUCTION), trench=np.zeros(n, bool),
        _upper_plate_rate=lambda s: (rate, neighbour, np.full(n, 1.e5)),
        therm_changed=np.zeros(n, bool), margin_budget={}, erosion_totals={}, area_ledger={}, ledger={})
    near = np.full(n, -1)
    near[band] = seg
    thick = np.full(n, 30000.)
    thick[band] = 10000.+np.array(volumes)
    left = thick.copy()
    if remaining is not None:
        left[band] = remaining
    out = CrustMixin._backarc_extension(sim, near, np.full(n, 250e3), thick, left)
    steps = sim.backarc_steps.copy()
    CrustMixin._backarc_strips(sim)
    moved = -out@area
    np.testing.assert_allclose(moved, sim.ledger.get('backarc', 0.), rtol=1.e-6)
    np.testing.assert_allclose(moved, sim.erosion_totals['backarc_stretched_m3'], rtol=1.e-13)
    return sim, steps, -out[band]


def test_new_backarc_sites_use_their_own_area_and_cancel_debits_and_strain_together():
    old, all_steps, before = _front_case([.001, 5000., 10000.], [0, 1, 2], [1., .5, 1.5], 'any', thermal=True)
    sim, steps, after = _front_case([.001, 5000., 10000.], [0, 1, 2], [1., .5, 1.5], 'breakup', thermal=True)
    assert len(all_steps) == 3 and steps == [all_steps[1]]
    assert before[0] > 0.
    np.testing.assert_array_equal(after, [0., 5000., 0.])
    assert old.backarc_rng.bit_generator.state == sim.backarc_rng.bit_generator.state
    np.testing.assert_array_equal(np.flatnonzero(sim.therm_changed), [4])
    np.testing.assert_array_equal(sim.world['therm'][[3, 5]], [-200., -200.])
    assert sim.world['therm'][4] == old.world['therm'][4] > -200.
    assert sim.plates[0].thick[10] == 10000.
    np.testing.assert_array_equal(sim.plates[0].mask[9:], [False, True, False])
    assert sim.margin_budget == {'backarc_unfunded_sites': 2}
    assert sim.erosion_totals['backarc_steps'] == 1
    assert sim.erosion_totals['backarc_expected_m2'] == old.erosion_totals['backarc_expected_m2']
    assert sim.area_ledger == {'backarc': .5e10}


def test_backarc_groups_share_credit_only_on_the_same_material_site():
    together, steps, out = _front_case([5000., 5000.], [0, 0], 1., 'breakup')
    assert len(steps) == 2 and together.plates[0].thick[6] == 10000.
    assert together.area_ledger == {'backarc': 1.e10}
    np.testing.assert_array_equal(out, [5000., 5000.])
    short, steps, out = _front_case([5000., 4999.], [0, 0], 1., 'breakup')
    assert not steps and not short.ledger and short.margin_budget == {'backarc_unfunded_sites': 1}
    np.testing.assert_array_equal(out, [0., 0.])
    apart, steps, out = _front_case([5000., 5000.], [0, 0], 1., 'breakup', plates=[0, 1])
    assert not steps and not apart.area_ledger and apart.margin_budget == {'backarc_unfunded_sites': 2}
    np.testing.assert_array_equal(out, [0., 0.])
    import pytest
    with pytest.raises(ValueError, match='backarc_strip'):
        _front_case([5000.], [0], 1., 'bogus')


def test_backarc_reserves_the_breakup_thickness_after_other_withdrawals():
    from planet_tectonics.lithosphere import stretched_age

    nominal = 30000.*(1.-np.exp(-1.))
    left = np.array([21000., 19000., 15000., 9000., 30000., 10000.+nominal])
    areas = [1., 1., .5, 1., 1., 1.]
    args = [np.full(6, 20000.), np.arange(6), areas]
    old, _, before = _front_case(*args, 'breakup', thermal=True, remaining=left)
    sim, steps, out = _front_case(*args, 'reserve', thermal=True, remaining=left)
    np.testing.assert_allclose(before, [nominal, nominal, 5000., 0., nominal, nominal])
    np.testing.assert_allclose(out, [11000., 0., 5000., 0., nominal, nominal])
    np.testing.assert_array_equal(left[out > 0.] - out[out > 0.] >= 10000., True)
    assert [i for i, _, _ in steps] == [0, 2, 4, 5]
    np.testing.assert_array_equal(np.flatnonzero(sim.therm_changed), [6, 8, 10, 11])
    # Both ratios can be below the zero-age thickness. Check the
    # actual thermal law on the remaining column including that limit.
    assert sim.world['therm'][6] == sim.t-stretched_age(100., 10000./21000., sim.p)
    assert sim.margin_budget == dict(backarc_overdraw_nodes=2, backarc_reserve_nodes=2,
                                     backarc_unfunded_sites=1)
    assert old.backarc_rng.bit_generator.state == sim.backarc_rng.bit_generator.state


def test_backarc_reserve_rechecks_the_shared_front_and_an_already_thin_donor():
    # A lightly stretched 11 km column can initially supply 1 km,
    # even when only 9 km remains. The other donor then acts alone.
    args = [[1000., 9000.], [0, 0]]
    former, steps, out = _front_case(*args, 1., 'breakup', remaining=[9000., 19000.])
    assert len(steps) == 2
    np.testing.assert_array_equal(out, [1000., 9000.])
    sim, steps, out = _front_case(*args, 1., 'reserve', remaining=[9000., 19000.], thermal=True)
    assert not steps and not sim.therm_changed.any()
    assert sim.margin_budget == dict(backarc_reserve_nodes=1, backarc_unfunded_sites=1)
    np.testing.assert_array_equal(out, 0.)
    sim, steps, out = _front_case(*args, .5, 'reserve', remaining=[9000., 19000.], thermal=True)
    assert len(steps) == 1
    np.testing.assert_array_equal(out, [0., 9000.])
    assert sim.plates[0].thick[6] == 18000.
