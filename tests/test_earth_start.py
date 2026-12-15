"""Earth Start comparisons run without the private reconstruction files."""
import json

import numpy as np
import pytest

from planet_reviews.atlas_terrain import grid, readings, terrain
from scripts import earth_start
from scripts.earth_drift import AGES


def test_wrap_diagonal_poles_and_isolated_land():
    z = np.full((12, 24), -20.)
    z[4, 0] = z[5, -1] = 100.
    z[0, 0] = z[0, 12] = 200.
    z[9, 5] = 20.
    assert terrain(z)['single_islands'] == 1
    g = grid(12)
    assert g.area.sum() == pytest.approx(4*np.pi*6371**2)
    for i, row in enumerate(g.nbr):
        assert all(i in g.nbr[j] for j in row)


def test_enclosed_water_is_measured_separately_from_marine_water():
    z = np.full((12, 24), -2000.)
    z[3:9, 5:16] = 100.
    z[6, 10] = 0.
    r = readings(z)
    assert r['raw']['single_holes'] == r['raw']['enclosed'] == 1
    assert r['raw']['enclosed_km2'] == pytest.approx(grid(12).area[6*24+10])
    assert r['marine']['enclosed'] == r['marine']['single_holes'] == 0
    assert r['marine']['land_pct'] > r['raw']['land_pct']


def test_area_bands_and_constant_latitude_step():
    z = np.broadcast_to([0., 200., 500., 1000., 2000., 4000., 4100., -10.], (4, 8))
    r = terrain(z)
    np.testing.assert_allclose(r['bands_pct_land'], [100/6]*6)
    assert r['above_1km_pct_land'] == pytest.approx(50)
    assert r['dry_step_m'] == 0
    assert r['land_pct'] == pytest.approx(75)
    assert r['dry_pair_pct'] == pytest.approx(75)
    z = np.full((4, 8), 400.)
    z[[0, -1]] = 2000.
    z[:, 0] = -1000.
    assert terrain(z)['median_m'] == 400.
    assert terrain(z)['dry_step_m'] == pytest.approx(1600*2/(2+np.sqrt(2)))
    with pytest.raises(ValueError, match='finite'):
        terrain(z*np.nan)


def test_equal_land_area_with_no_overlap_keeps_both_waterlines():
    z = np.tile([-1000.]*6+[200.]*6, (6, 1))
    model = -z
    row = earth_start.comparison(z, model)
    for k in ('1', '3'):
        for mode in ('raw', 'marine'):
            assert row[k]['land_errors'][mode] == pytest.approx(
                dict(missed_pct=50., extra_pct=50., disagreement_pct=100.))
            assert row[k]['model'][mode]['median_m'] == pytest.approx(1000.)
    np.testing.assert_array_equal(model, -z)


def test_geography_distinguishes_a_closed_lake_from_missing_land():
    z = np.full((12, 24), -2000.)
    z[3:9, 5:16] = 100.
    model = z.copy()
    model[6, 10] = 0.
    err = earth_start.comparison(z, model)['1']['land_errors']
    area = grid(12).area
    assert err['raw']['missed_pct'] == pytest.approx(100*area[6*24+10]/area.sum())
    assert err['raw']['extra_pct'] == err['marine']['disagreement_pct'] == 0.
    assert model[6, 10] == 0.


def test_launcher_keeps_historical_start_settings():
    assert earth_start.parameters('water_load_rule=column') == {'water_load_rule': 'column'}
    for bad in ('start_poles=forces', 'threads=1', 'dt_myr=2', 'te_m=nan', 'water_volume_km3=1e9'):
        with pytest.raises(ValueError):
            earth_start.parameters(bad)
    with pytest.raises(SystemExit):
        earth_start.main(['--from-run', 'dummy', '--arm', 'te_m=20000'])
    for mode in (['--from-run', 'dummy'], ['--independent']):
        for flag in (['--reconcile-coasts'], ['--reconcile-coasts', 'motion'], ['--reconcile-coasts', 'attached']):
            with pytest.raises(SystemExit):
                earth_start.main([*mode, *flag])


def test_attached_coasts_require_an_unbroken_dry_path_on_the_same_plate():
    from types import SimpleNamespace
    from scripts.earth_relief import detached_additions
    # A line of eight nodes, with a dry continental anchor at the left and
    # a submerged continental site at the right. The plate changes after 5.
    g = SimpleNamespace(nbr=np.array([[i-1, i+1 if i<7 else -1] for i in range(8)]))
    owner = np.array([0]*6+[1]*2)
    c = np.array([True]+[False]*6+[True])
    z = np.array([100.]*7+[-1.])
    risk = np.zeros(8, bool)

    def detached():
        return np.flatnonzero(detached_additions(g, owner, c, z, risk)).tolist()

    assert detached() == [6]
    risk[3] = True
    assert detached() == [4, 5, 6]
    risk[3] = False
    z[3] = 0.
    assert detached() == [4, 5, 6]
    z[7] = 1.
    assert detached() == [4, 5]
    z[[0,7]] = -1.
    assert detached() == [1, 2, 4, 5, 6]


def test_motion_screen_uses_both_plate_frames_and_the_whole_window():
    from planet_grid.sphere_graph import CubeSphere
    from planet_grid.fields import nearest_nodes
    from scripts.earth_relief import collision_risk
    g = CubeSphere(24)
    i = nearest_nodes(g, np.array([[1., 0., 0.]]))[0]
    # A quarter-turn maps i onto j exactly, including any off-axis grid offset.
    j = nearest_nodes(g, g.xyz[[i]]@np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]]))[0]
    owner = np.zeros(g.size, int)
    owner[j] = 1
    c = np.zeros(g.size, bool)
    c[j] = True
    z = np.full(g.size, -2000.)
    z[i] = 100.
    # Meets the other plate in step six. The centres are separated again by step ten.
    spin = np.array([0., 0., np.pi/12*g.radius/1e4])

    def check(a, b):
        return np.flatnonzero(collision_risk(g, owner, [a*spin, b*spin], c, z)).tolist()

    assert check(1, 0) == check(0, -1) == check(.5, -.5) == [i]
    assert check(-1, 0) == check(1, 1) == check(0, 0) == []
    c[j] = False
    z[j] = 300.
    assert check(1, 0) == [i]
    z[j] = z[i]
    assert check(1, 0) == [j]
    with pytest.raises(ValueError, match='Euler'):
        check(np.nan, 0)


def test_exchange_preserves_area_and_uses_nearest_surviving_ocean_age():
    from types import SimpleNamespace
    from scripts.earth_relief import reconcile_coasts
    lon = np.radians(np.arange(-150., 180., 60.))
    idx = np.arange(6)
    g = SimpleNamespace(size=6, xyz=np.column_stack((np.cos(lon), np.sin(lon), np.zeros(6))),
                        area=np.ones(6)*1e6, nbr=np.column_stack(((idx-1)%6, (idx+1)%6)),
                        dist=np.full((6, 2), 1000.))
    ages = np.array([25., 10., np.nan, np.nan, np.nan, 70.])
    before = ages.copy()
    z = np.tile([-2000., 500., -4000., -300., 100., -3500.], (3, 1))
    updated, info = reconcile_coasts(g, ages, z)
    kept, empty = reconcile_coasts(g, ages, z, protect=idx == 1)
    np.testing.assert_array_equal(kept, before)
    assert empty['added_km2'] == empty['removed_km2'] == 0
    np.testing.assert_array_equal(ages, before)
    np.testing.assert_array_equal(updated, [25., np.nan, 25., np.nan, np.nan, 70.])
    assert info['added_km2'] == info['removed_km2'] == 1.
    assert info['mean_fill_km'] == info['max_fill_km'] == 2.
    assert info['discarded_ocean_pct'] == pytest.approx(100/3)
    same, unchanged = reconcile_coasts(g, updated, z)
    np.testing.assert_array_equal(same, updated)
    assert not any(unchanged.values())
    with pytest.raises(ValueError, match='submerged'):
        reconcile_coasts(g, np.full(6, 10.), z)
    with pytest.raises(ValueError, match='finite'):
        reconcile_coasts(g, ages, z*np.nan)


def test_full_launcher_wires_the_central_history(tmp_path, monkeypatch):
    sim = type('MockSim', (), {'state': lambda self: {}, 'p': {'te_m': 20000, 'threads': 2}})()
    calls = []

    def prepare(path, coast_reference, coast_method):
        assert coast_method == 'full'
        calls.append((path, coast_reference))

    monkeypatch.setattr(earth_start, 'prepare', prepare)
    monkeypatch.setattr(earth_start, 'historical', lambda path, k, params: (sim, dict(perturbation=k)))
    monkeypatch.setattr(earth_start, 'monitor', lambda *args: {})
    monkeypatch.setattr(earth_start, 'record', lambda *args, **kw: calls.append(args))
    monkeypatch.setattr(earth_start, 'CubeSphere', lambda n: n)
    monkeypatch.setattr(earth_start, 'equirect_nodes', lambda g, h: (g, h))
    monkeypatch.setattr(earth_start, 'report', lambda *args: calls.append(args))
    out = tmp_path/'run'
    earth_start.main(['--out', str(out), '--arm', 'te_m=20000', '--independent'])
    meta = dict(perturbation=0, changes={'te_m': 20000}, params_effective={'te_m': 20000, 'threads': 2})
    assert calls == [(out/'initial.npz', None), (sim, out/'historical', 0, meta),
                     (out, out/'historical', (217, 720), None)]
    with pytest.raises(FileExistsError):
        earth_start.main(['--out', str(out)])


def test_viewer_profiles_are_optional(tmp_path):
    from scripts.earth_history import viewer
    rows = [dict(age=t) for t in range(250, 0, -10)]
    for profiles in (None, {'model': [dict(median_m=300.)]*len(AGES)}):
        viewer(tmp_path, {'model': rows}, {}, {'model': ['']*len(AGES)}, {}, 'model', {}, profiles)
        text = (tmp_path/'index.html').read_text(encoding='utf-8')
        data = json.loads(text.split('type="application/json">')[1].split('</script>')[0])
        assert data['profiles'] == profiles


def test_histogram_transfer_and_longitude_wrap():
    from scripts.earth_relief import continental_heights, sample
    # Equal-area rows on this grid. The upper half includes the shelf.
    z = np.array([[-4000., -3000., -1800., -50.], [-2200., 200., 500., 800.]])
    result = continental_heights(np.array([4, 1, 3, 2]), np.ones(4), 8., z)
    np.testing.assert_allclose(result, [800, -50, 500, 200])
    xyz = np.array([[-1., 0., 0.], [-1., -0., 0.], [0., 0., 1.]])
    np.testing.assert_allclose(sample(z, xyz), [z[:, [0, -1]].mean()]*2+[z[0, 1:3].mean()])
    with pytest.raises(ValueError):
        continental_heights(np.arange(2), np.ones(2), 8., -abs(z))


def test_inferred_crust_is_installed_in_material_without_surface_override(tmp_path):
    from planet_grid.sphere_graph import CubeSphere
    from scripts.earth_relief import continental_heights, infer, infer_aligned, install, restore, sample, save
    from scripts.historical_start import HistoricalSim
    # The n=32 fixture under-resolves flexure and the inversion diverges.
    g = CubeSphere(64)
    data = dict(owner=(g.xyz[:, 1] < 0.).astype(int), ages=np.where(g.xyz[:, 0] > .3, np.nan, 70.),
                velocity=np.array([[1., 0., 0.], [-1., 0., 0.]]))
    sim = HistoricalSim(g, data, 0)
    before = sim.state()
    ref = np.tile([-4500., -3500., -3200., -2700., -2000., 100., 300., 900.], (4, 1))
    with pytest.raises(ValueError, match='per node'):
        infer_aligned(sim, ref)
    with pytest.raises(ValueError, match='finite'):
        infer_aligned(sim, np.full(g.size, np.nan))
    thick, fit = infer(sim, ref, spatial=True)
    with pytest.raises(ValueError, match='unit sampling'):
        infer(sim, ref, spatial=True, reference_xyz=2*g.xyz)
    with pytest.raises(ValueError, match='unit sampling'):
        infer(sim, ref, reference_xyz=g.xyz)
    # A half turn in the sampling coordinates is equivalent to moving
    # the original map by half its width. Use distinct heights here as
    # sub-ulp interpolation noise can break ties in a constant strip.
    xyz = g.xyz*np.array([-1., -1., 1.])
    varied = ref+np.random.default_rng(208).uniform(-10., 10., ref.shape)
    shifted, _ = infer(sim, varied, spatial=True, reference_xyz=xyz)
    rolled, _ = infer(sim, np.roll(varied, 4, axis=1), spatial=True)
    np.testing.assert_allclose(shifted, rolled, atol=1e-6)
    assert not np.array_equal(thick, shifted)
    c = before['continental']
    bare = sim.surface(sed=np.where(c, 0., sim.world['sed']))[0]
    rank = np.argsort(np.lexsort((bare[c], sample(ref, g.xyz[c]))))
    direct = np.full(g.size, np.nan)
    direct[c] = continental_heights(rank, g.area[c], g.area.sum(), ref)
    aligned, meta = infer_aligned(sim, direct)
    np.testing.assert_array_equal(aligned, thick)
    assert meta == fit
    for k, v in before.items():
        np.testing.assert_array_equal(sim.state()[k], v)
    install(sim, thick, fit['sea_m'])
    after = sim.state()
    water = np.maximum(-after['elevation_m'].astype(float), 0)@g.area/1e9
    assert water == pytest.approx(1.335e9, rel=1e-6)
    assert not np.array_equal(before['crust_thickness_m'][c], after['crust_thickness_m'][c])
    np.testing.assert_array_equal(before['crust_thickness_m'][~c], after['crust_thickness_m'][~c])
    np.testing.assert_array_equal(before['sediment_m'], after['sediment_m'])
    for pl in sim.plates:
        np.testing.assert_array_equal(pl.thick[pl.cont], thick[pl.cont].astype('f'))
    np.testing.assert_allclose(sim.surface()[0], after['elevation_m'], atol=1.)
    save(tmp_path, thick, fit)
    variant = HistoricalSim(g, data, 1)
    assert restore(tmp_path, variant) == fit
    for k, v in after.items():
        np.testing.assert_array_equal(variant.state()[k], v)
    with pytest.raises(FileExistsError):
        save(tmp_path, thick, fit)
    sim.step()
    with pytest.raises(ValueError, match='before initial'):
        install(sim, thick, fit['sea_m'])


def test_prescribed_velocity_and_topology_guard():
    from types import SimpleNamespace
    from scripts.earth_replay import prescribe
    pl = SimpleNamespace(id=0, Q=np.eye(3))
    sim = SimpleNamespace(g=SimpleNamespace(radius=6371000.), plates=[pl], p={'dt_myr': 1.})
    matrix = np.diag([-1., -1., 1.])
    rotations = [(np.array([0., 0., 1.]), -np.pi, matrix)]
    expected = prescribe(sim, rotations)
    np.testing.assert_array_equal(pl.axis, [0., 0., -1.])
    assert pl.speed == pytest.approx(np.pi*637.1)
    np.testing.assert_array_equal(expected[0], matrix)
    pl.id = 2
    with pytest.raises(ValueError, match='unchanged'):
        prescribe(sim, rotations)


@pytest.mark.parametrize('option', [[], ['full'], ['motion'], ['attached']])
def test_experimental_surface_cannot_recalibrate_its_own_initial_crust(tmp_path, monkeypatch, option):
    from types import SimpleNamespace
    calls = []

    def historical(path, member, changes):
        calls.append(changes)
        return SimpleNamespace(state=lambda: {'elevation_m': np.array([0.])}, p=dict(te_m=20000)), {}

    monkeypatch.setattr(earth_start, 'historical', historical)

    def prepare(path, coast_reference, coast_method):
        assert coast_method == (option or ['full'])[0]
        calls.append(coast_reference)
        return dict(discarded_ocean_pct=2.)

    monkeypatch.setattr(earth_start, 'prepare', prepare)
    monkeypatch.setattr(earth_start, 'read_earth', lambda t: t)
    monkeypatch.setattr(earth_start, 'infer', lambda sim, ref, spatial: (np.array([ref]), {'sea_m': 0.}))
    monkeypatch.setattr(earth_start, 'install', lambda sim, thick, sea: calls.append(int(thick[0])))
    monkeypatch.setattr(earth_start, 'monitor', lambda *args: {})
    monkeypatch.setattr(earth_start, 'CubeSphere', lambda n: n)
    monkeypatch.setattr(earth_start, 'equirect_nodes', lambda g, h: (g, h))
    monkeypatch.setattr(earth_start, 'report', lambda *args: None)
    earth_start.main(['--out', str(tmp_path/'test'), '--arm', 'te_m=20000', '--initial-only',
                      '--reconcile-coasts', *option])
    assert calls == [250, None, {'te_m': 20000}, 250]
    info = json.loads((tmp_path/'test'/'initial.json').read_text())
    assert info['params_effective'] == {'te_m': 20000}
    assert info['coast_fit'] == dict(discarded_ocean_pct=2.)


def test_start_warnings_expose_changed_initial_surface():
    ref = dict(median_m=320, land_pct=29., above_1km_pct_land=4., dry_step_m=74.,
               enclosed=17, small_pct_land=.08)
    initial = dict(Earth=dict(raw=ref), model=dict(raw=ref.copy()))
    fit = dict(volume_change_pct=-11.)
    assert earth_start.start_warnings(initial, fit) == []
    initial['model']['raw'].update(median_m=840., enclosed=72)
    assert earth_start.start_warnings(initial, fit) == ['median height', 'enclosed water']
