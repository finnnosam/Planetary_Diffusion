"""The physical slab input follows confirmed material losses. No target spectrum is involved."""
from types import SimpleNamespace

import numpy as np
import pytest

from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import slab_supply as supply
from planet_tectonics.mantle_flow import MantleFlow, SlabRecord, thermal_mass_excess
from planet_tectonics.plates import PARAMS, PlateSim


def test_nearest_requires_the_same_ordered_pair_and_local_crossing():
    g = CubeSphere(16)
    x = 0
    y = g.nbr[x, 0]
    far = np.argmin(g.xyz@g.xyz[x])
    cells = np.array([x, y, far])
    down, over = np.array([2, 1, 3]), np.array([1, 2, 2])
    hit, dist, reach = supply.match_trenches(
        g, np.array([x, x, -1, x]), np.array([1, 3, 1, 4]), np.array([2]*4),
        cells, down, over, np.full(3, .05), 1.)
    np.testing.assert_array_equal(hit, [1, 2, -1, -1])
    np.testing.assert_array_equal(dist <= reach, [True, False, False, False])


def _case():
    g = CubeSphere(12)
    plate = SimpleNamespace(id=1, Q=np.eye(3), cont=np.zeros(g.size, bool),
                            born=np.full(g.size, -100.), under=np.zeros(g.size, int))
    sim = SimpleNamespace(g=g, p=PARAMS, t=0., plates=[plate], world={'cont': plate.cont.copy()},
                          owner=np.full(g.size, 2), b_other=np.full(g.size, 2),
                          b_normal=np.zeros_like(g.xyz), trench=np.zeros(g.size, bool),
                          conv_rate=np.zeros(g.size), mantle=SimpleNamespace(flow=SimpleNamespace(record=SlabRecord())))
    n = g.nbr[0, 0]
    sim.owner[n] = 1
    sim.trench[n] = True
    sim.b_normal[n] = np.cross(g.xyz[n], [1., 0., 0.])
    sim.b_normal[n] /= np.linalg.norm(sim.b_normal[n])
    sim.conv_rate[n] = .08
    return sim, plate, n


def _step(sim, plate, hidden, gone):
    mask = np.arange(sim.g.size) == 0
    supply.begin(sim)
    sim.t += 1
    plate.under[0] = plate.under[0]+1 if hidden else 0
    supply.collect(sim, plate, np.arange(sim.g.size), mask & hidden, mask & gone)
    supply.finish(sim)


@pytest.mark.parametrize('last_free', [True, False])
def test_matched_motion_pair_survives_change_of_cover(last_free):
    sim, plate, n = _case()
    if last_free:
        _step(sim, plate, False, False)
    _step(sim, plate, True, False)
    first = sim._slab_pending
    assert tuple(v.item() for v in first[-3:]) == (1, 2, 1.)
    sim.owner[0] = 3
    sim.trench[n] = False
    _step(sim, plate, True, False)
    for a,b in zip(first, sim._slab_pending, strict=True):
        np.testing.assert_array_equal(a,b)
    _step(sim, plate, True, True)
    assert sim.mantle.flow.record.size == 1


def test_old_pending_record_has_unknown_front_after_restart():
    sim, plate, n = _case()
    _step(sim, plate, True, False)
    sim._slab_pending = sim._slab_pending[:7]
    sim.owner[0] = 3
    sim.trench[n] = False
    _step(sim, plate, True, False)
    down, over, time = sim._slab_pending[-3:]
    assert down.item() == over.item() == -1 and np.isnan(time.item())
    _step(sim, plate, True, True)
    assert sim.mantle.flow.record.size == 1


def test_wait_for_confirmation_charge_entry_age_and_travel_only_once():
    sim, plate, n = _case()
    r = sim.mantle.flow.record
    _step(sim, plate, True, False)
    sim.trench[n] = False
    _step(sim, plate, True, False)
    _step(sim, plate, True, False)
    assert r.size == 0
    _step(sim, plate, True, True)
    assert sim.slab_supply['first_hidden'] == 1
    assert r.size == 1 and r.born[0] == 1.
    mass = sim.g.area[0]*thermal_mass_excess(101., PARAMS['rho_mantle'], PARAMS['rho_water'])
    assert r.total_mass() == pytest.approx(mass)
    np.testing.assert_array_equal(r.pos[0], sim.g.xyz[n])
    r.advance(1., sim.g.radius, arrival=5.)
    assert r.z[0] == pytest.approx(.08*4.e6*r.sd)
    r.advance(1., sim.g.radius, arrival=6.)
    assert r.z[0] == pytest.approx(.08*5.e6*r.sd)
    _step(sim, plate, False, False)
    assert r.size == 1


@pytest.mark.parametrize('change', ['exposed', 'younger', 'opposite', 'opening', 'continental'])
def test_unconfirmed_or_ineligible_material_cannot_supply_a_slab(change):
    sim, plate, n = _case()
    if change == 'opposite':
        sim.b_other[n] = 3
    if change == 'opening':
        sim.conv_rate[n] *= -1
    if change == 'continental':
        plate.cont[0] = True
    _step(sim, plate, True, False)
    sim.trench[n] = False
    if change == 'exposed':
        _step(sim, plate, False, False)
    if change == 'younger':
        plate.born[0] = -20.
    _step(sim, plate, True, True)
    assert sim.mantle.flow.record.size == 0
    assert sim.slab_supply['removed'] == int(change != 'continental')
    assert sim.slab_supply['matched'] == 0


def test_last_free_match_and_removal_fallback():
    for key in ('last_free', 'at_removal'):
        sim, plate, n = _case()
        if key == 'last_free':
            _step(sim, plate, False, False)
        sim.trench[n] = False
        _step(sim, plate, True, False)
        sim.trench[n] = key == 'at_removal'
        _step(sim, plate, True, True)
        assert sim.slab_supply[key] == 1
        assert sim.slab_supply['matched'] == 1


def test_variable_burial_times_cross_660_and_exit_without_mass_loss():
    g = CubeSphere(12)
    r = SlabRecord()
    r.deposit(np.eye(3), np.roll(np.eye(3), 1, axis=1), np.array([1., 2., 3.]), np.full(3, .1),
              np.array([-1., -9., -230.]))
    r.advance(1., g.radius, arrival=0.)
    assert r.size == 2 and r.exited_kg == 3.
    assert r.z[1] == pytest.approx(660e3+(9.e6-660e3/(.1*r.sd))*.012)
    assert r.total_mass()+r.exited_kg == r.deposited_kg


@pytest.mark.skipif(not (DATA/'mantle/visc.sh08').exists(), reason='viscosity profile missing')
def test_physical_flow_uses_raw_stress_and_velocity_at_every_amplitude():
    g = CubeSphere(24)
    f = MantleFlow(g, dict(PARAMS, flow_power='physical', threads=1))
    assert f.target_power is None
    f.record.deposit(np.eye(3), np.roll(np.eye(3), 1, axis=1), np.full(3, 1.e18), np.full(3, .1), -10.)
    f.record.advance(10., g.radius)
    f.update()
    h, v = f.h_air.copy(), f.placed_velocity().copy()
    assert np.any(h) and np.any(v) and f.placed_velocity() is f.v_xyz
    for factor in (1.e-6, 2., 1.e5):
        f.record.mass[:] = 1.e18*factor
        f.update()
        np.testing.assert_allclose(f.h_air/factor, h, atol=1.e-10)
        np.testing.assert_allclose(f.placed_velocity()/factor, v, atol=1.e-14)


@pytest.mark.skipif(not (DATA/'mantle/visc.sh08').exists(), reason='viscosity profile missing')
@pytest.mark.parametrize('claim', ['nearest', 'footprint', 'local'])
def test_generated_physical_restart_keeps_pending_entries_and_mass(tmp_path, claim):
    from scripts import plate_checkpoint
    g = CubeSphere(32)
    params = dict(threads=1, flow_power='physical', claim_rule=claim)
    a = PlateSim(g, seed=3, params=params)
    a.run(3)
    assert a._slab_pending is not None
    path = tmp_path/'physical.npz'
    plate_checkpoint._write(a, path, 'physical')
    b = plate_checkpoint._read(path, g.n, 3, 1, 'physical', PlateSim(g, seed=3, params=params))
    for _ in range(8):
        before = a.mantle.flow.record.deposited_kg
        a.step()
        b.step()
        assert a.slab_supply == b.slab_supply
        np.testing.assert_allclose(a.mantle.flow.record.deposited_kg, before+a.slab_supply['supplied_kg'])
        assert a.slab_supply['matched_kg'] <= a.slab_supply['removed_kg']
        np.testing.assert_array_equal(a.mantle.flow.h_air, b.mantle.flow.h_air)
        np.testing.assert_array_equal(a.state()['elevation_m'], b.state()['elevation_m'])
    assert np.any(a.mantle.flow.h_air)

@pytest.mark.parametrize('rule, expected', [('domain', 0), ('material', 1), ('burial', 1)])
def test_motion_domain_can_hide_the_actual_overriding_grid(rule, expected):
    sim, plate, _ = _case()
    sim.crossing_rule = rule
    sim.material_owner = sim.owner.copy()
    sim.owner[0] = plate.id
    sim._crossing_aliases = {}
    _step(sim, plate, True, True)
    assert sim.slab_supply['matched'] == expected


def test_crossing_rejects_wrong_host_even_when_motion_label_looks_valid():
    sim, plate, _ = _case()
    sim.crossing_rule = 'material'
    sim.material_owner = np.full(sim.g.size, 3)
    sim._crossing_aliases = {}
    _step(sim, plate, True, True)
    assert sim.slab_supply['matched'] == 0


@pytest.mark.parametrize('rule, expected', [('material', 0), ('burial', 1)])
def test_crossing_between_first_burial_and_consumption(rule, expected):
    sim, plate, n = _case()
    sim.crossing_rule = rule
    sim.material_owner = sim.owner.copy()
    sim.owner[0] = plate.id
    for step in range(1, 5):
        sim.trench[n] = step in (2, 3)
        sim._crossing_aliases = {}
        _step(sim, plate, True, step == 4)
        assert sim.mantle.flow.record.size == (expected if step == 4 else 0)
    assert sim.slab_supply.get('while_hidden', 0) == expected
    if expected:
        assert sim.mantle.flow.record.born[0] == 2.


def test_crossing_uses_aliases_at_front_date_and_keeps_raster_address():
    sim, plate, n = _case()
    sim.crossing_rule = 'burial'
    sim.material_owner = np.full(sim.g.size, 9)
    sim.owner[n] = 7
    sim._crossing_aliases = {plate.id: 7, 9: 2}
    _step(sim, plate, False, False)
    sim.trench[n] = False
    sim._crossing_aliases = {}
    _step(sim, plate, True, False)
    assert sim._slab_pending[0].tolist() == [plate.id*sim.g.size]
    assert tuple(v.item() for v in sim._slab_pending[-3:]) == (7, 2, 1.)
    sim._crossing_aliases = {}
    _step(sim, plate, True, True)
    assert sim.slab_supply['last_free'] == 1


@pytest.mark.parametrize('change', ['exposed', 'younger', 'other_grid'])
def test_intermediate_crossing_requires_same_continuously_buried_column(change):
    sim, plate, n = _case()
    sim.crossing_rule = 'burial'
    sim.material_owner = sim.owner.copy()
    for step in range(1, 5):
        sim.trench[n] = step == 2
        sim._crossing_aliases = {}
        if step == 3:
            if change == 'younger':
                plate.born[0] += 1
            if change == 'other_grid':
                plate.id = 8
                sim._crossing_aliases = {8: 1}
        _step(sim, plate, step != 3 or change != 'exposed', step == 4)
        if step == 2:
            assert sim._slab_pending is not None
    assert sim.slab_supply['matched'] == sim.mantle.flow.record.size == 0


@pytest.mark.parametrize('factor', [0., .5, 2.])
def test_footprint_scales_thermal_mass_once_at_confirmation(factor):
    sim, plate, _ = _case()
    sim.p = dict(PARAMS, claim_rule='footprint')
    plate.ocean_m2 = sim.g.area*factor
    _step(sim, plate, True, False)
    assert sim.slab_supply['supplied_kg'] == 0.
    _step(sim, plate, True, True)
    area = sim.g.area[0]*factor
    assert sim.slab_supply['matched_m2'] == area
    assert sim.slab_supply['removed_m2'] == area
    assert sim.slab_supply['supplied_kg'] == pytest.approx(
        area*thermal_mass_excess(101., PARAMS['rho_mantle'], PARAMS['rho_water']))
    assert sim.mantle.flow.record.size == int(factor > 0.)


def _incoming():
    from planet_tectonics.params import COLLISION

    sim, plate, n = _case()
    sim.crossing_rule = 'incoming'
    sim.material_owner = np.full(sim.g.size, 9)
    sim.owner[0] = 7
    sim.btype = np.zeros(sim.g.size, int)
    sim.btype[0] = COLLISION
    sim.world['cont'][0] = True
    sim.trench[n] = False
    sim.b_normal[0] = sim.b_normal[n]
    sim.conv_rate[0] = .08
    plate.ocean_m2 = .7*sim.g.area
    return sim, plate, n


def _burial(sim, plate, step, *, hidden=True):
    sim._crossing_aliases = {plate.id: 7, 9: 2}
    _step(sim, plate, hidden, step == 4)


@pytest.mark.parametrize('arrival', [1, 2, 3])
def test_covered_contact_uses_actual_incoming_plate_once(arrival):
    sim, plate, n = _incoming()
    record = sim.mantle.flow.record
    for step in range(1, 5):
        sim.conv_rate[0] = .08 if step==arrival else 0.
        _burial(sim, plate, step)
        assert record.size == int(step==4)
        assert sim.world['cont'][0] and not sim.trench[0]
    assert sim.slab_supply['covered'] == 1
    assert record.born[0] == arrival
    assert record.total_mass() == pytest.approx(plate.ocean_m2[0]*thermal_mass_excess(
        100.+arrival, PARAMS['rho_mantle'], PARAMS['rho_water']))


@pytest.mark.parametrize('block', ['continent', 'same_motion', 'other', 'other_side', 'opening',
                                   'transform', 'zero_area', 'stale', 'resurface', 'no_normal'])
def test_incoming_requires_a_current_closing_ocean_contact(block):
    sim, plate, _ = _incoming()
    if block == 'continent':
        plate.cont[0] = True
    if block == 'same_motion':
        sim.material_owner[0] = 7
        sim.b_other[0] = 7
    if block == 'other':
        sim.material_owner[0] = 8
    if block == 'other_side':
        sim.owner[0] = 2
    if block == 'opening':
        sim.conv_rate[0] *= -1
    if block == 'transform':
        # Positive normal component alone is insufficient on a shear boundary.
        from planet_tectonics.params import TRANSFORM
        sim.btype[0] = TRANSFORM
    if block == 'zero_area':
        plate.ocean_m2[0] = 0.
    if block == 'stale':
        plate.under[0] = PARAMS['hidden_steps']
    if block == 'no_normal':
        sim.b_normal[0] = 0.
    for step in range(1, 5):
        if block=='resurface' and step==2:
            assert sim._slab_pending is not None
            sim.conv_rate[0] = 0.
        _burial(sim, plate, step, hidden=block!='resurface' or step!=2)
    assert sim.mantle.flow.record.size == 0
    assert sim.slab_supply['matched'] == 0


def test_visible_trench_remains_first_choice_when_covered_contact_also_exists():
    sim, plate, n = _incoming()
    sim.trench[n] = True
    sim.owner[n] = 7
    for step in range(1, 5):
        _burial(sim, plate, step)
    assert sim.slab_supply['first_hidden'] == 1
    assert sim.slab_supply['covered'] == 0
    assert sim.mantle.flow.record.size == 1
    np.testing.assert_array_equal(sim.mantle.flow.record.pos[0], sim.g.xyz[n])
