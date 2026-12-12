"""Earth Start comparisons run without the private reconstruction files."""
import json

import numpy as np
import pytest

from planet_reviews.atlas_terrain import grid, readings, shoreline, terrain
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


def test_matched_land_respects_ties_and_never_edits_inputs():
    z = np.tile(np.arange(-5., 7.), (6, 1))
    model = z+1
    row = earth_start.comparison(z, model)
    for k in ('1', '3'):
        assert row[k]['matched']['land_pct'] == pytest.approx(row[k]['Earth']['raw']['land_pct'])
    assert row['1']['shift_m'] == pytest.approx(1.5)
    assert shoreline(model, .51) == pytest.approx(1.5)
    np.testing.assert_array_equal(model, z+1)


def test_launcher_keeps_historical_start_settings():
    assert earth_start.parameters('water_load_rule=column') == {'water_load_rule': 'column'}
    for bad in ('start_poles=forces', 'threads=1', 'dt_myr=2', 'te_m=nan'):
        with pytest.raises(ValueError):
            earth_start.parameters(bad)
    with pytest.raises(SystemExit):
        earth_start.main(['--from-run', 'dummy', '--arm', 'te_m=20000'])


def test_full_launcher_wires_the_central_history(tmp_path, monkeypatch):
    sim = type('MockSim', (), {'state': lambda self: {}})()
    calls = []
    monkeypatch.setattr(earth_start, 'prepare', lambda path: calls.append(path))
    monkeypatch.setattr(earth_start, 'historical', lambda path, k, params: (sim, dict(perturbation=k)))
    monkeypatch.setattr(earth_start, 'monitor', lambda *args: {})
    monkeypatch.setattr(earth_start, 'record', lambda *args, **kw: calls.append(args))
    monkeypatch.setattr(earth_start, 'CubeSphere', lambda n: n)
    monkeypatch.setattr(earth_start, 'equirect_nodes', lambda g, h: (g, h))
    monkeypatch.setattr(earth_start, 'report', lambda *args: calls.append(args))
    out = tmp_path/'run'
    earth_start.main(['--out', str(out), '--arm', 'te_m=20000', '--independent'])
    assert calls == [out/'initial.npz', (sim, out/'historical', 0, dict(perturbation=0, changes={'te_m': 20000})),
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
    from scripts.earth_relief import infer, install, restore, save
    from scripts.historical_start import HistoricalSim
    # The n=32 fixture under-resolves flexure and the inversion diverges.
    g = CubeSphere(64)
    data = dict(owner=(g.xyz[:, 1] < 0.).astype(int), ages=np.where(g.xyz[:, 0] > .3, np.nan, 70.),
                velocity=np.array([[1., 0., 0.], [-1., 0., 0.]]))
    sim = HistoricalSim(g, data, 0)
    before = sim.state()
    ref = np.tile([-4500., -3500., -3200., -2700., -2000., 100., 300., 900.], (4, 1))
    thick, fit = infer(sim, ref, spatial=True)
    for k, v in before.items():
        np.testing.assert_array_equal(sim.state()[k], v)
    install(sim, thick, fit['sea_m'])
    c = before['continental']
    after = sim.state()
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


def test_experimental_surface_cannot_recalibrate_its_own_initial_crust(tmp_path, monkeypatch):
    from types import SimpleNamespace
    calls = []

    def historical(path, member, changes):
        calls.append(changes)
        return SimpleNamespace(state=lambda: {'elevation_m': np.array([0.])}), {}

    monkeypatch.setattr(earth_start, 'historical', historical)
    monkeypatch.setattr(earth_start, 'prepare', lambda path: None)
    monkeypatch.setattr(earth_start, 'read_earth', lambda t: t)
    monkeypatch.setattr(earth_start, 'infer', lambda sim, ref, spatial: (np.array([ref]), {'sea_m': 0.}))
    monkeypatch.setattr(earth_start, 'install', lambda sim, thick, sea: calls.append(int(thick[0])))
    monkeypatch.setattr(earth_start, 'monitor', lambda *args: {})
    monkeypatch.setattr(earth_start, 'CubeSphere', lambda n: n)
    monkeypatch.setattr(earth_start, 'equirect_nodes', lambda g, h: (g, h))
    monkeypatch.setattr(earth_start, 'report', lambda *args: None)
    earth_start.main(['--out', str(tmp_path/'test'), '--arm', 'te_m=20000', '--initial-only'])
    assert calls == [None, {'te_m': 20000}, 250]


def test_start_warnings_expose_changed_initial_surface():
    ref = dict(median_m=320, land_pct=29., above_1km_pct_land=4., dry_step_m=74.,
               enclosed=17, small_pct_land=.08)
    initial = dict(Earth=dict(raw=ref), model=dict(raw=ref.copy()))
    fit = dict(volume_change_pct=-11.)
    assert earth_start.start_warnings(initial, fit) == []
    initial['model']['raw'].update(median_m=840., enclosed=72)
    assert earth_start.start_warnings(initial, fit) == ['median height', 'enclosed water']
