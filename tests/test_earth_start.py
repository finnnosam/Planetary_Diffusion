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
    earth_start.main(['--out', str(out), '--arm', 'te_m=20000'])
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
