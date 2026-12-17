"""Historical motion and mantle diagnostics without downloaded reconstruction files."""
import numpy as np
import pytest

from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plate import Plate
from scripts.earth_drift import AGES
from scripts.earth_forced import COLUMNS, STATE, change_host, drive, load_stage
from scripts.earth_mantle import PARCEL, inherit, similarity
from scripts.earth_motion import METRICS, compare_errors, integrity, score, submerged
from scripts.historical_start import Driven


def fixture(*, changes=None, slabs=None):
    g = CubeSphere(32)
    ages = np.where(g.xyz[:, 0] > .3, np.nan, 70.)
    data = dict(owner=(g.xyz[:, 1] < 0.).astype(int), ages=ages, velocity=[[1., 0., 0.], [-1., 0., 0.]])
    if slabs is not None:
        data['slabs'] = slabs
    return Driven(g, data, 0, changes)


def test_transfer_carries_extensive_and_intensive_properties_once():
    g = CubeSphere(16)
    a, b = (Plate(i, g.size, [0, 0, 1], 0.) for i in range(2))
    a.mask[0] = True
    for k in COLUMNS+STATE:
        getattr(a, k)[0] = 1
    b.mask[0] = True
    target = np.full(g.size, b.id)
    world = np.arange(g.size)
    assert change_host(g, a, b, np.array([0]), target, world) == g.area[0]
    moved, = np.flatnonzero(b.mask)[1:]
    assert not a.mask[0] and not a.cont[0] and b.mask.sum() == 2
    for k in COLUMNS:
        np.testing.assert_allclose(getattr(b, k)[moved]*g.area[moved], g.area[0], rtol=1e-6)
    for k in STATE:
        assert getattr(b, k)[moved] == 1
    b.mask[:] = True
    a.mask[1] = True
    assert change_host(g, a, b, np.array([1]), target, world) == 0 and a.mask[1]


@pytest.mark.parametrize('mode', ['legacy', 'open', 'occupied', 'foreign'])
def test_contested_transfer_checks_later_neighbours(mode):
    # 2 takes 17, 4 wins 18. Donor 3 ranks 18, 17 and then 35.
    g = CubeSphere(16)
    a, b = (Plate(i, g.size, [0, 0, 1], 0) for i in [2, 5])
    a.Q = rotation([1, 2, -3], .321)
    donors = np.array([2, 3, 4])
    a.mask[donors] = True
    for key in COLUMNS:
        getattr(a, key)[donors] = [100., 200., 300.]
    a.cont[3] = True
    target = np.full(g.size, a.id)
    target[[17, 18]] = b.id
    if mode != 'foreign':
        target[35] = b.id
    if mode == 'occupied':
        b.mask[35] = True
        b.thick[35] = 735.
    area = change_host(g, a, b, donors, target, np.arange(g.size), complete_search=mode != 'legacy')
    moved = mode == 'open'
    assert a.mask[3] != moved and b.cont[35] == moved
    assert b.mask[35] == (moved or mode == 'occupied')
    if mode == 'occupied':
        assert b.thick[35] == 735.
    assert area == pytest.approx(g.area[[2, 3, 4] if moved else [2, 4]].sum())
    for key in COLUMNS:
        arr = getattr(b, key)
        np.testing.assert_allclose(arr[[17, 18]]*g.area[[17, 18]], [100*g.area[2], 300*g.area[4]], rtol=1e-6)
        if moved:
            assert arr[35]*g.area[35] == pytest.approx(200*g.area[3], rel=1e-6)


def test_topology_change_and_motion(tmp_path):
    sim = fixture()
    labels = np.where(sim.owner == 1, 22, np.where(sim.g.xyz[:, 2] > .2, 33, 11))
    np.savez(tmp_path/'240.npz', owner=labels, age=240, network=np.array([], int), missing=[],
             velocity=np.empty((0, 3)), ids=[11, 22, 33], omega=[[0, 0, 0], [0, 0, .01], [0, .01, 0]])
    hosts, stats = drive(sim, dict(zip((11, 44), sim.plates)), tmp_path, 240)
    assert stats['retired'] == [[44, 22]]
    assert stats['network_rule'] == 'persist'
    assert stats['created'] == [22, 33] and stats['transfer_km2'] > 0
    assert stats['mismatch_pct'] == 0 and stats['crust_delta_km3'] == 0
    assert not sim.events and len(sim.plates) == 3
    np.testing.assert_allclose(hosts[33].Q, rotation(np.array([0., 1., 0.]), .01), atol=1e-10)


@pytest.mark.parametrize('policy,continental,inherit', [(None, False, True), ('retain', False, False),
                                                          ('retain', True, True)])
def test_retiring_grid_at_plate_birth(policy, continental, inherit):
    from scripts.earth_forced import transfer

    sim = fixture()
    sim.parent_frame = policy
    parent, old = sim.plates
    g = sim.g
    cap = g.xyz[:, 2] < -.8
    parent.mask[:] = parent.cont[:] = ~cap
    parent.thick[:] = 30000.
    parent.sed[:] = 1000.
    old.mask[:] = cap
    old.cont[:] = cap & continental
    old.Q = rotation([0., 0., 1.], .2)
    old.under[cap] = 1  # must survive even without a vacancy
    sim.owner = np.where(cap, old.id, parent.id)
    labels = np.where(g.xyz[:, 2] < .3, 33, 11)
    donors = np.flatnonzero((labels == 33) & ~cap)
    pairs = []
    sim._on_host_move = lambda src, i, dst, j: pairs.append((src.id, i, dst.id, j))
    hosts, stats = transfer(sim, {11: parent, 44: old}, labels, {11: None, 33: None})
    assert stats['retired'] == [[44, 33]]
    assert (hosts[33] is old) == inherit
    assert old.mask[cap].all()
    if not inherit:
        assert sim.remnants == {old.id: 33}
        assert stats['parent_frame'] == 'retain' and stats['remnant_grids'] == 1
        np.testing.assert_array_equal(hosts[33].Q, parent.Q)
        assert len(pairs) == 1
        src, i, dst, j = pairs[0]
        assert src == parent.id and dst == hosts[33].id
        np.testing.assert_array_equal(np.sort(i), donors)
        np.testing.assert_array_equal(i, j)
        np.testing.assert_array_equal(hosts[33].thick[donors], 30000.)
        np.testing.assert_array_equal(hosts[33].sed[donors], 1000.)
        assert not parent.mask[donors].any()
        # A one-event trial must keep rotating hidden ocean on subsequent stages.
        sim.parent_frame = None
        _, stats = transfer(sim, hosts, labels, {11: None, 33: None})
        assert sim.remnants == {old.id: 33} and stats['remnant_grids'] == 1


def test_retirement_does_not_stack_continents_into_occupied_cells():
    from scripts.earth_forced import configure_motion, transfer

    sim = fixture(changes=dict(flow_power='physical', mantle_interface='partial'))
    configure_motion(sim)
    dst, src = sim.plates
    # A retiring patch above a full plate. None of its neighbours can accept a column.
    patch = sim.owner == src.id
    dst.mask[:] = dst.cont[:] = True
    src.mask[:] = src.cont[:] = patch
    for p in (dst, src):
        p.thick[:] = 35000.
        p.sed[:] = 200.
    labels = np.full(sim.g.size, 11)
    hosts, info = transfer(sim, {11: dst, 22: src}, labels, {11: None})
    assert info['retain_continents'] and info['retired'] == [[22, 11]]
    assert sim.remnants == {src.id: 11} and not sim.events
    assert info['crust_delta_km3'] == info['sediment_delta_km3'] == 0
    np.testing.assert_array_equal(src.mask, patch)
    np.testing.assert_array_equal(dst.thick, 35000.)
    np.testing.assert_array_equal(dst.sed, 200.)
    # The next stage can accept the same material without doubling its thickness.
    dst.mask[patch] = dst.cont[patch] = False
    _, info = transfer(sim, hosts, labels, {11: None})
    assert src not in sim.plates and not sim.remnants
    assert info['crust_delta_km3'] == info['sediment_delta_km3'] == 0
    assert dst.mask.all() and dst.cont.all()
    np.testing.assert_array_equal(dst.thick, 35000.)


@pytest.mark.parametrize('weld', [False, True])
def test_prescribed_refill_under_another_grid_does_not_clone_crust(weld):
    from scripts.earth_forced import configure_motion
    from planet_tectonics import ocean_area

    sim = fixture(changes=dict(flow_power='physical', mantle_interface='partial'))
    configure_motion(sim, weld_continents=weld)
    plate, other = sim.plates
    g = sim.g
    j = np.argmax(g.xyz @ np.array([.8, .5, .1]))
    src = g.nbr[j, 0]
    assert plate.mask[g.nbr[j]].all() and plate.cont[src]
    plate.mask[j] = plate.cont[j] = False
    other.mask[j] = True
    other.cont[j] = False
    other.thick[j] = 7000.
    other.born[j] = other.therm[j] = -300.
    values = dict(thick=71500., sed=350., rock=100., cold=3000., arc_load=500.)
    for key, v in values.items():
        getattr(plate,key)[src] = v
    sim._forward_cache = {}
    if ocean_area.claim_rule(sim) == 'footprint':
        ocean_area.measure(sim)
    idx, claimed = sim._claims()
    sim._world_from(idx, claimed)
    assert sim.owner[j] == other.id
    z = np.zeros(g.size)
    sim._update_rasters(z, idx, z.copy(), z.copy())
    assert plate.mask[j] and plate.cont[j]
    cells = [src, j]
    for key, v in values.items():
        column = getattr(plate,key)[cells]
        assert column[0] == column[1]
        area = g.area[cells].sum() if weld else g.area[src]
        assert column @ g.area[cells] == pytest.approx(v*area, rel=1.e-6)


def test_retirement_follows_remaining_area_and_retries_vacancies():
    from scripts.earth_forced import transfer

    sim = fixture()
    sim.separate_grids = sim.follow_material = True
    a, retiring = sim.plates
    b = sim._new_plate([0., 0., 1.], 0.)
    # Most cells can go to 11. Only the patch assigned to 22 is occupied.
    patch = retiring.mask & (sim.g.xyz[:, 2] > .5)
    b.mask[:] = patch
    labels = np.where(patch, 22, 11)
    hosts, stats = transfer(sim, {11: a, 44: retiring, 22: b}, labels, {11: None, 22: None})
    assert stats['retired'] == [[44, 11]] and stats['transfer_km2'] > 0
    assert stats['mismatch_pct'] == 0 and stats['remnant_grids'] == 1
    # Global sums use a different reduction order after reassignment.
    assert abs(stats['crust_delta_km3']) < 1e-5 and abs(stats['sediment_delta_km3']) < 1e-6
    assert sim.remnants == {retiring.id: 22}
    np.testing.assert_array_equal(retiring.mask, patch)
    # Even with the same rotation the material should transfer when space opens.
    b.mask[:] = False
    hosts, stats = transfer(sim, hosts, labels, {11: None, 22: None})
    assert not sim.remnants and retiring not in sim.plates
    assert stats['transfer_km2'] == pytest.approx(sim.g.area[patch].sum()/1e6)
    np.testing.assert_array_equal(b.mask, patch)


@pytest.mark.parametrize('domains', [False, True])
def test_remnant_rotation_and_restart(tmp_path, monkeypatch, domains):
    from scripts import earth_forced as driver
    from scripts.plate_origins import FIELDS

    sim = fixture()
    sim.run(10)
    sim.separate_grids = sim.follow_material = True
    if domains:
        sim.advect_domains = True
        sim.parent_frame = 'retain'
    a, retiring = sim.plates
    q = retiring.Q.copy()
    (tmp_path/'initial.json').write_text('{}')
    for name in ('initial.npz', 'relief.npz'):
        (tmp_path/name).write_bytes(b'original')
    (tmp_path/'forced').mkdir()
    for age, key in ((240, 11), (239, 44)):
        np.savez(tmp_path/f'{age}.npz', owner=np.full(sim.g.size, key), age=age,
                 network=np.array([], int), missing=[], velocity=np.empty((0, 3)),
                 ids=[key], omega=[[0, 0, .01]])
    # Leave a buried patch that cannot be regridded during assignment.
    retiring.under[retiring.mask & (sim.g.xyz[:, 2] > .5)] = 1
    hosts, stats = drive(sim, {11: a, 44: retiring}, tmp_path, 240)
    assert stats['remnant_grids'] == 1 and sim.remnants == {retiring.id: 11}
    np.testing.assert_allclose(retiring.Q, rotation(np.array([0., 0., 1.]), .01)@q, atol=1e-10)
    driver.save_checkpoint(tmp_path, tmp_path/'forced', sim, hosts)
    monkeypatch.setattr(driver, 'restored', lambda *args: (fixture(), {}))
    other, lookup = driver.resume(tmp_path, 239)
    assert other.separate_grids and other.follow_material and other.remnants == sim.remnants
    if domains:
        assert other.advect_domains and stats['advect_domains']
        np.testing.assert_array_equal(other.material_owner, sim.material_owner)
        assert (other.owner == a.id).all() and not other.trench.any()
    else:
        assert 'material_plate_id' not in other.state()
    # The original reconstructed ID returns while its successor retires.
    hosts, stats = drive(sim, hosts, tmp_path, 239)
    replay, repeated = drive(other, lookup, tmp_path, 239)
    assert stats == repeated and stats['retired'] == [[11, 44]]
    assert hosts[44].id == replay[44].id == a.id and sim.remnants == other.remnants
    x, y = sim.state(), other.state()
    if domains:
        np.testing.assert_array_equal(x['material_plate_id'], y['material_plate_id'])
    for key in FIELDS:
        np.testing.assert_array_equal(x[key], y[key])


def test_network_velocity_and_missing_rotation_are_audited(tmp_path):
    g = CubeSphere(8)
    owner = np.full(g.size, 701)
    owner[:3] = [-1, 101, -1]
    np.savez(tmp_path/'120.npz', age=120, ids=[701], owner=owner, omega=[[0., 0., 0.]],
             network=[0, 2], velocity=[[3., 4., 0.], [np.nan]*3], missing=[101])
    labels, _, stats = load_stage(tmp_path, 120, g)
    assert (labels == 701).all()
    assert stats['network_missing'] == 1 and stats['network_error_km_myr'] == pytest.approx(5.)
    assert stats['approximate_pct'] == pytest.approx(100*g.area[:3].sum()/g.area.sum())
    with pytest.raises(ValueError, match='Invalid stage'):
        load_stage(tmp_path, 120, CubeSphere(16))


def test_submerged_mask_excludes_ocean_and_uses_native_areas(tmp_path):
    import base64
    path = tmp_path/'map.npz'
    np.savez(path, elevation_m=[0., -5000., 500.], continental=[True, False, True])
    index = np.repeat([[0, 1, 2, 0]], 4, axis=0).repeat(4, axis=1)
    mask, pct = submerged(path, index, np.array([1., 5., 3.]))
    assert base64.b64decode(mask) == bytes([0b10010000])
    assert pct == 25.


def test_score_excludes_start_and_extra_dates():
    rows = {t: [dict.fromkeys(METRICS, x) for x in (0, 10, 8 if t < 250 and not t % 10 else 200)] for t in AGES}
    result = score(rows)
    assert result['improved'] and len(result['dates']) == 25 and result['prescribed']['median_m'] == 8
    rows[0][2]['median_m'] = 9
    assert not score(rows)['improved']
    with pytest.raises(ValueError, match='complete'):
        integrity([dict(t=-250)])
    data = [dict(t=t, peak=4500, minimum=0 if t == -80 else 7000) for t in range(-250, 1)]
    assert integrity(data)['warning'] and integrity(data)['zero_ma'] == [80]


def test_motion_report_distinguishes_thin_crust_from_zero():
    rows = [dict(t=t, peak=7000., minimum=1.) for t in range(-250, 1)]
    rows[159]['minimum'] = .0008393
    rows[160]['minimum'] = .2
    checks = integrity(rows)
    assert checks['thin_ma'] == [91, 90] and checks['minimum_ma'] == 91
    assert not checks['zero_ma'] and not checks['warning']
    rows[170]['minimum'] = 0.
    checks = integrity(rows)
    assert checks['warning'] and checks['zero_ma'] == [80] and checks['thin_ma'] == [91, 90]
    rows[190]['peak'] = np.nan
    with pytest.raises(ValueError, match='Nonfinite'):
        integrity(rows)


def test_support_score_does_not_reuse_early_maps():
    rows = {t: [dict.fromkeys(METRICS, x) for x in (0, 5, 4 if t <= 200 else 300)] for t in AGES}
    result = compare_errors(rows, first=200, names=('inherited', 'slabs'))
    assert result['dates'] == list(range(200, -1, -10))
    assert result['slabs']['median_m'] == 4
    assert result['inherited']['land_pct'] == 5


def test_transfer_report_keeps_sign_date_and_magnitude_and_distinguishes_legacy():
    from scripts.earth_motion import coverage

    rows = [{} for _ in range(11)]
    for age in range(240, 0, -1):
        rows.append(dict(approximate_pct=0., network_pct=0., missing_pct=0., mismatch_pct=0.,
                         network_error_km_myr=None, network_missing=0, transfer_km2=0.,
                         crust_delta_km3=-64475. if age == 3 else 0., sediment_delta_km3=0.))
    rows[-1]['crust_delta_km3'] = 4.
    old = coverage(rows)
    assert old['network_rule'] == 'nearest'
    assert 'unread_carried' not in old
    assert old['crust_delta_km3'] == dict(max_abs=64475., sum_abs=64479., signed_peak=-64475., peak_departure_ma=3)
    assert old['sediment_delta_km3']['peak_departure_ma'] is None
    for row in rows[11:]:
        row['unread_carried'] = 0
    rows[-3].update(unread_carried=2, crust_delta_km3=.003)
    rows[11]['sediment_delta_km3'] = -.1
    new = coverage(rows)
    assert new['unread_carried'] == 2
    assert new['crust_delta_km3']['peak_departure_ma'] == 1
    assert new['crust_delta_km3']['signed_peak'] == 4.
    assert new['sediment_delta_km3']['peak_departure_ma'] == 240
    for row in rows[11:]:
        row.update(network_rule='persist', network_changed_km2=1.)
    rows[-1]['network_changed_km2'] = 20.
    updated = coverage(rows)
    assert updated['network_rule'] == 'persist'
    assert updated['network_changed_km2']['peak_departure_ma'] == 1
    rows[0]['network_rule'] = 'nearest'
    with pytest.raises(ValueError, match='network rule'):
        coverage(rows)
    rows[0]['network_rule'] = 'persist'
    rows[-5]['sediment_delta_km3'] = float('nan')
    with pytest.raises(ValueError, match='Nonfinite prescribed transfer'):
        coverage(rows)


def test_prescribed_report_keeps_the_original_atlas(tmp_path, monkeypatch):
    import sys
    from scripts import earth_motion as motion

    with pytest.raises(ValueError, match='subdirectory'):
        motion.compare(tmp_path, '../outside')
    with pytest.raises(ValueError, match='Inconsistent prescribed'):
        motion.coverage([{}]*12+[dict(complete_host_search=True)])
    with pytest.raises(ValueError, match='unread continental'):
        motion.coverage([{}]*12+[dict(unread_carried=2)])
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--forced-folder', 'replay'])
    with pytest.raises(SystemExit):
        motion.main()
    captured = []
    monkeypatch.setattr(motion, 'compare', lambda *args: captured.append(args))
    for flags in ([], ['--forced-folder', 'replay']):
        monkeypatch.setattr(sys, 'argv', ['earth_motion', '--report', str(tmp_path), *flags])
        motion.main()
    assert captured == [(tmp_path, 'forced'), (tmp_path, 'replay')]


def test_motion_arm_is_shared_and_cannot_change_water(tmp_path, monkeypatch):
    import json
    import sys
    from scripts import earth_forced as driver, earth_motion as motion

    def capture(command):
        assert command[-2:] == ['--arm', 'lake_fill_rule=exact,flow_power=physical,mantle_interface=partial']
        raise RuntimeError('Intercept free trajectory')

    monkeypatch.setattr(motion.subprocess, 'Popen', capture)
    for mode, spec in [('--report', 'lake_fill_rule=exact'), ('--out', 'water_volume_km3=1')]:
        monkeypatch.setattr(sys, 'argv', ['earth_motion', mode, str(tmp_path/'run'), '--arm', spec])
        with pytest.raises(SystemExit):
            motion.main()
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--out', str(tmp_path/'run'), '--arm', 'lake_fill_rule=exact'])
    with pytest.raises(RuntimeError, match='Intercept free trajectory'):
        motion.main()
    from types import SimpleNamespace
    sim = SimpleNamespace(p={'lake_fill_rule': 'exact', 'profile': (1, 2)})

    def restore(root, changes, forced):
        assert root == tmp_path and changes == {'lake_fill_rule': 'exact'} and forced
        return sim, {}

    monkeypatch.setattr(driver, 'restored', restore)
    path = tmp_path/'initial.json'
    path.write_text(json.dumps({'changes': {'lake_fill_rule': 'exact'}}))
    assert driver._restore_driver(tmp_path) == (sim, {'changes': {'lake_fill_rule': 'exact'}})
    path.write_text(json.dumps({'changes': {'lake_fill_rule': 'exact'}, 'params_effective': sim.p}))
    assert driver._restore_driver(tmp_path)[1]['params_effective']['profile'] == [1, 2]
    sim.p['profile'] = (1, 3)
    with pytest.raises(ValueError, match='Effective parameters'):
        driver._restore_driver(tmp_path)
    path.write_text(json.dumps({'changes': {'water_volume_km3': 1.}}))
    with pytest.raises(ValueError, match='water inventory'):
        driver._restore_driver(tmp_path)


@pytest.mark.parametrize('method', ['motion', 'attached'])
def test_motion_launcher_passes_collision_check_only_to_fresh_starts(tmp_path, monkeypatch, method):
    import sys
    from scripts import earth_motion

    captured = []

    def capture(args):
        captured.extend(args)
        raise RuntimeError('Stopped before simulation')

    monkeypatch.setattr(earth_motion.subprocess, 'Popen', capture)
    for flag in ('--report', '--out'):
        monkeypatch.setattr(sys, 'argv', ['earth_motion', flag, str(tmp_path/'new'), '--reconcile-coasts', method])
        if flag == '--report':
            with pytest.raises(SystemExit):
                earth_motion.main()
        else:
            with pytest.raises(RuntimeError, match='Stopped before simulation'):
                earth_motion.main()
    assert 'scripts.earth_start' in captured
    assert captured[-2:] == ['--reconcile-coasts', method]


def test_inherited_slabs_require_fresh_start_and_reach_motion_launcher(tmp_path, monkeypatch):
    import sys
    from scripts import earth_motion, earth_start
    option = ['--slabs', 'prior']
    for other in (['--independent'], ['--from-run', 'other']):
        with pytest.raises(SystemExit):
            earth_start.main([*option, *other])
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--report', 'previous', *option])
    with pytest.raises(SystemExit):
        earth_motion.main()
    captured = []

    def capture(args):
        captured.extend(map(str, args))
        raise RuntimeError('Stop before simulation')

    monkeypatch.setattr(earth_motion.subprocess, 'Popen', capture)
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--out', str(tmp_path/'new'), *option])
    with pytest.raises(RuntimeError, match='Stop before'):
        earth_motion.main()
    assert captured[-2:] == option


def test_mantle_history_preserves_unrelated_fields_and_checks_age(tmp_path):
    sim = fixture()
    a, b = fixture().mantle, sim.mantle
    r = a.flow.record
    r.deposit(np.eye(3), np.roll(np.eye(3), 1, axis=1), np.full(3, 1.e17), np.full(3, .06), -300.)
    r.advance(50., a.g.radius)
    a.flow.update()
    path = tmp_path/'slabs.npz'
    data = dict(n=a.g.n, t=-250, dip=a.p['slab_dip_deg'], sink=a.p['lm_sink_mm_yr'],
                h_air=a.flow.h_air, deposited=r.deposited_kg, exited=r.exited_kg,
                **{k: getattr(r, k) for k in PARCEL})
    np.savez(path, **dict(data, born=np.full(3, -249.)))
    with pytest.raises(ValueError, match='Invalid slab history'):
        inherit(fixture().mantle, path)
    np.savez(path, **data)
    inherit(b, path)
    assert np.any(a.flow.h_air)
    np.testing.assert_array_equal(b.topography(-250.), a.flow.h_air+b.swells(-250.))
    np.testing.assert_array_equal(a.swells(-250.), b.swells(-250.))
    match = similarity(a.flow.h_air, b.flow.h_air, a.g.area)
    assert match['correlation'] == pytest.approx(1.) and match['relative_rms'] < 1e-9
    measured = fixture(slabs=path)
    bounded = fixture(slabs=path, changes={'flow_power': 'bounded'})
    physical = fixture(slabs=path, changes={'flow_power': 'physical'})
    for trial in (bounded, physical):
        for field in ('thick', 'sed', 'rock', 'therm'):
            np.testing.assert_array_equal(measured.world[field], trial.world[field])
        np.testing.assert_array_equal(measured.mantle.flow.raw_power, trial.mantle.flow.raw_power)
        np.testing.assert_array_equal(trial.dyn, trial.mantle.topography(-250.))
    assert physical.mantle.flow.target_power is None
    assert np.linalg.norm(bounded.mantle.flow.h_air) < np.linalg.norm(measured.mantle.flow.h_air)
    np.savez(path, **dict(data, h_air=data['h_air']+1.))
    with pytest.raises(AssertionError):
        fixture(slabs=path, changes={'flow_power': 'bounded'})


@pytest.mark.parametrize('params', [None, {'dyn_rule': 'slabs'}, {'residual_time': 'arc'}])
def test_earth_restore_rejects_legacy_mantle(tmp_path, params):
    import json
    from scripts import earth_replay
    info = dict(changes={}, params_effective=params)
    (tmp_path/'initial.json').write_text(json.dumps(info))
    with pytest.raises(ValueError, match='Legacy Earth Start'):
        earth_replay.restored(tmp_path, None, True)


def test_prescribed_checkpoint_replays_topology_change_and_checks_inputs(tmp_path, monkeypatch):
    from scripts import earth_forced as driver
    from scripts.plate_origins import FIELDS, monitor
    import json

    root = tmp_path
    out = root/'forced'
    out.mkdir()
    stages = root/'stages'
    stages.mkdir()
    (root/'initial.json').write_text('{"inherited_slabs": true}')
    for name in ('initial.npz', 'slabs.npz', 'relief.npz'):
        (root/name).write_bytes(b'original')

    sim = fixture()
    sim.run(10)
    hosts = dict(zip((11, 44), sim.plates, strict=True))
    driver.save_checkpoint(root, out, sim, hosts)
    assert not hasattr(sim, 'host_keys')
    with pytest.raises(FileExistsError):
        driver.save_checkpoint(root, out, sim, hosts)
    monkeypatch.setattr(driver, 'restored', lambda *args: (fixture(), {}))
    other, lookup = driver.resume(root, 240)
    assert other.complete_host_search
    assert other.network_rule == 'persist'
    assert other.carry_unread
    assert lookup[44] is other.plates[1]
    rows = [{} for _ in range(10)]
    for age in (240, 239):
        if age == 239:
            labels = np.where(sim.owner == 1, 22, np.where(sim.g.xyz[:, 2] > .2, 33, 11))
            np.savez(stages/'240.npz', owner=labels, age=240, network=np.array([], int), missing=[],
                     velocity=np.empty((0, 3)), ids=[11, 22, 33], omega=[[0, 0, 0], [0, 0, .01], [0, .01, 0]])
            hosts, stats = drive(sim, hosts, stages, 240)
            assert stats['created'] == [22, 33] and stats['retired'] == [[44, 22]]
        else:
            stats = {}
        state = sim.state()
        if age in AGES:
            np.savez(out/f'{age}.npz', **{k: state[k] for k in FIELDS}, time_myr=-age)
        rows.append(dict(**monitor(sim, state), sea=float(state['sea_level_m']), **stats))

    def write():
        (out/'history.jsonl').write_text('\n'.join(map(json.dumps, rows)))
    write()
    driver.verify(root, 'forced', 240, 239)
    rows[-1].pop('network_rule')
    write()
    with pytest.raises(ValueError, match='network rule'):
        driver.verify(root, 'forced', 240, 239)
    rows[-1]['network_rule'] = 'persist'
    rows[-1].pop('complete_host_search')
    write()
    with pytest.raises(ValueError, match='host search'):
        driver.verify(root, 'forced', 240, 239)
    rows[-1]['complete_host_search'] = True
    assert rows[-1].pop('unread_carried') == 0
    write()
    with pytest.raises(ValueError, match='unread continental'):
        driver.verify(root, 'forced', 240, 239)
    rows[-1]['unread_carried'] = 0
    rows[-1]['created'] = []
    write()
    with pytest.raises(ValueError, match='239 Ma on created'):
        driver.verify(root, 'forced', 240, 239)
    (root/'slabs.npz').write_bytes(b'changed')
    with pytest.raises(ValueError, match='version'):
        driver.resume(root, 240)


def test_prescribed_restart_age_limits():
    from scripts.earth_forced import checkpoint_ages
    for ages in ([0], [241], [100, 100], [229]):
        with pytest.raises(ValueError, match='checkpoint ages'):
            checkpoint_ages(ages, years=20)
    assert checkpoint_ages([240,230], years=20) == [240,230]


def test_transient_peak_is_distinct_from_committed_integrity():
    from scripts.plate_origins import erosion_peak

    sim = fixture()
    sim.step()
    state = sim.state()
    rows = [dict(t=t, minimum=7000., peak=3500.) for t in range(-250, 1)]
    assert 'before_erosion' not in integrity(rows)
    rows[1].update(erosion_peak(sim, state))
    sim.z_last[7] = 74500.
    rows[200].update(erosion_peak(sim, state))
    result = integrity(rows)
    assert result['before_erosion'] == dict(age_ma=50, node=7, peak_m=74500.,
                                            committed_m=float(state['elevation_m'][7]))
    assert result['peak_m'] == 3500. and not result['warning']


@pytest.mark.parametrize('saved', [None, 'exact'])
def test_prior_prescribed_restart_uses_recorded_lakes_only(tmp_path, monkeypatch, saved):
    from scripts import earth_forced as driver

    for name in ('initial.npz', 'relief.npz'):
        (tmp_path/name).write_bytes(b'initial')
    (tmp_path/'initial.json').write_text('{"changes":{}}')
    out = tmp_path/'forced'
    out.mkdir()
    sim = fixture()
    sim.t = -240.
    if saved is None:
        del sim.p['lake_fill_rule']
    else:
        sim.p['lake_fill_rule'] = saved
    # This older snapshot predates both network policy and checkpoint stamping.
    sim.host_keys = {}
    driver.plate_checkpoint._write(sim, out/'restart-240.npz', driver._identity(tmp_path))
    del sim.host_keys
    sim.t = -230.
    sim.p['te_m'] += 1.
    driver.save_checkpoint(tmp_path, out, sim, {})

    def rebuild(*args):
        fresh = fixture()
        fresh.p['lake_fill_rule'] = 'coupled'
        return fresh, {}

    monkeypatch.setattr(driver, 'restored', rebuild)
    restored, _ = driver.resume(tmp_path, 240)
    assert restored.network_rule == 'nearest'
    assert restored.p['lake_fill_rule'] == (saved or 'linear')
    with pytest.raises(ValueError, match='defaults'):
        driver.resume(tmp_path, 230)


def test_incoming_transfer_cannot_recreate_ocean_in_vacated_slot():
    from scripts.earth_forced import configure_motion
    from planet_tectonics import ocean_area

    sim = fixture(changes=dict(flow_power='physical', mantle_interface='partial'))
    configure_motion(sim, crossing_rule='incoming')
    g = sim.g
    src, dst = sim.plates
    i = np.argmax(g.xyz@np.array([-.8, .6, .1]))
    assert src.mask[i] and not src.cont[i] and not dst.mask[i]
    # The two frames initially coincide. The transferred site remains in
    # the world and is surrounded by live ocean on its original grid.
    nodes = np.arange(g.size)
    change_host(g, src, dst, np.array([i]), np.full(g.size,dst.id), nodes)
    assert not src.mask[i] and dst.mask[i]
    ocean_area.measure(sim)
    sim._forward_cache = {}
    idx, claims = sim._claims()
    sim._world_from(idx, claims)
    assert sim.owner[i] == dst.id and not sim.new_crust[i]
    z = np.zeros(g.size)
    sim._update_rasters(z, idx, z.copy(), z.copy())
    assert not src.mask[i] and dst.mask[i]
    assert src.ocean_m2[i] == 0.
    assert dst.ocean_m2[i] == pytest.approx(g.area[i])


@pytest.mark.parametrize('contact_rule', ['raster', 'geometry', 'continuity'])
def test_incoming_checkpoint_replays_previously_covered_contact(tmp_path, monkeypatch, contact_rule):
    from scripts import earth_forced as driver
    from scripts import earth_contacts
    from planet_tectonics import ocean_area

    def start():
        return fixture(changes=dict(flow_power='physical', mantle_interface='partial'))

    a = start()
    monkeypatch.setattr(earth_contacts, 'lines', lambda t, h: [])
    driver.configure_motion(a, crossing_rule='incoming', contact_rule=contact_rule)
    a.run(10)
    (tmp_path/'initial.json').write_text('{}')
    for name in ('initial.npz','relief.npz'):
        (tmp_path/name).write_bytes(b'original')
    (tmp_path/'forced').mkdir()
    hosts = dict(zip((11,22),a.plates,strict=True))
    for t in (240,239):
        np.savez(tmp_path/f'{t:03}.npz', owner=np.where(a.g.xyz[:,1]<0,22,11), age=t,
                 network=np.array([],int), missing=[], velocity=np.empty((0,3)),
                 ids=[11,22], omega=[[0,0,.01],[0,0,-.01]])
    hosts,_ = driver.drive(a,hosts,tmp_path,240)
    assert a._slab_covered is not None
    assert not hasattr(a, '_contacts')
    if contact_rule != 'raster':
        p = a.plates[0]
        i = np.flatnonzero(p.mask & ~p.cont & (p.under == 0))[:2]
        assert len(i) == 2
        a._seam_reads = {p.id: (i, i[::-1])}
    driver.save_checkpoint(tmp_path,tmp_path/'forced',a,hosts)
    monkeypatch.setattr(driver,'restored',lambda *args: (start(),{}))
    b,lookup = driver.resume(tmp_path,239)
    assert b.crossing_rule=='incoming' and ocean_area.claim_rule(b)=='footprint'
    assert getattr(b, 'contact_rule', 'raster') == contact_rule
    if contact_rule != 'raster':
        np.testing.assert_array_equal(b._seam_reads[p.id], a._seam_reads[p.id])
    for x,y in zip(a._slab_covered,b._slab_covered,strict=True):
        np.testing.assert_array_equal(x,y)
    for p,q in zip(a.plates,b.plates,strict=True):
        np.testing.assert_array_equal(p.ocean_m2,q.ocean_m2)
    driver.drive(a,hosts,tmp_path,239)
    driver.drive(b,lookup,tmp_path,239)
    assert a.slab_supply==b.slab_supply
    np.testing.assert_array_equal(a.state()['elevation_m'],b.state()['elevation_m'])


def test_prescribed_restart_missing_strip_rule(tmp_path, monkeypatch):
    import json
    from scripts import earth_forced as driver, earth_replay

    for name in ('initial.npz', 'relief.npz'):
        (tmp_path/name).write_bytes(b'initial')
    out = tmp_path/'forced'
    out.mkdir()
    sim = fixture()
    del sim.p['backarc_strip']
    info = {'changes': {}, 'params_effective': sim.p}
    (tmp_path/'initial.json').write_text(json.dumps(info))
    sim.t = -240.
    driver.save_checkpoint(tmp_path, out, sim, {})
    sim.t = -230.
    sim.p['te_m'] += 1.
    driver.save_checkpoint(tmp_path, out, sim, {})

    def fresh(path, member, changes, **kwargs):
        assert changes is None
        new = fixture()
        new.p['backarc_strip'] = 'breakup'
        return new, {}

    monkeypatch.setattr(earth_replay, 'historical', fresh)
    monkeypatch.setattr(earth_replay, 'restore', lambda *a: None)
    old, _ = driver.resume(tmp_path, 240)
    assert old.p['backarc_strip'] == 'any'
    with pytest.raises(ValueError, match='defaults'):
        driver.resume(tmp_path, 230)
