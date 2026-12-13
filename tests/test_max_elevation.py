"""The production peak review must see between-save highs and identify older coverage."""
import json

import numpy as np
import pytest

from tools import max_elevation as review


def fixtures(root, name='seed1001', peaks=(-50., 9040., 8100.), *, legacy=False):
    seed = root/name
    snaps = seed/'snapshots'
    snaps.mkdir(parents=True)
    series = []
    for time, peak in zip([-2., -1., 0.], peaks, strict=True):
        row = dict(time_myr=time)
        if not legacy:
            row['max_elevation_m'] = peak
        series.append(row)
        if time != -1.:
            np.savez(snaps/f't{time:+07.1f}.npz', elevation_m=[peak-10., peak], time_myr=time)
    stats = dict(years=2, params_effective={'dt_myr': 1.}, series=series, present=series[-1])
    (seed/'stats.json').write_text(json.dumps(stats))
    return seed


def test_mixed_coverage_in_one_combination(tmp_path, capsys):
    old = fixtures(tmp_path, 'seed1001', legacy=True)
    new = fixtures(tmp_path, 'seed1002')
    np.savez(old/'snapshots'/'t+0000.0-plates.npz', plates=[0, 1])
    assert review.run_max(old) == (8100., 0.)
    assert review.run_max(new) == (9040., -1.)
    review.main([str(tmp_path)])
    out = capsys.readouterr().out
    assert 'FAILS' in out and '2 snapshots only' in out and '3 states' in out
    review.main([str(tmp_path), '--limit', '9040'])
    assert 'passes' in capsys.readouterr().out
    (old/'stats.json').unlink()
    assert review.run_max(old) == (8100., 0.)


@pytest.mark.parametrize('peaks,expected', [((-8., -2., -5.), (-2., -1.)),
                                            ((0., -1., 0.), (0., 0.)),
                                            ((8850., 8850., 13.), (8850., -1.))])
def test_highest_node_is_on_the_finished_map_even_if_drowned(tmp_path, peaks, expected):
    assert review.run_max(fixtures(tmp_path, peaks=peaks)) == expected


@pytest.mark.parametrize('fault', ['short', 'missing', 'bad-time', 'nan', 'infinite', 'disagrees', 'present'])
def test_bad_records_do_not_fall_back_to_saved_maps(tmp_path, fault):
    seed = fixtures(tmp_path)
    path = seed/'stats.json'
    data = json.loads(path.read_text())
    rows = data['series']
    if fault == 'short':
        del rows[1]
    elif fault == 'missing':
        del rows[1]['max_elevation_m']
    elif fault == 'bad-time':
        rows[1]['time_myr'] = -.8
    elif fault == 'present':
        data['present']['max_elevation_m'] += 1.
    elif fault == 'disagrees':
        rows[0]['max_elevation_m'] += 1.
    else:
        rows[1]['max_elevation_m'] = float('nan' if fault == 'nan' else 'inf')
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match='[Ee]levation'):
        review.run_max(seed)


def test_bad_saved_maps_and_missing_data_do_not_pass(tmp_path):
    seed = tmp_path/'seed1001'
    folder = seed/'snapshots'
    folder.mkdir(parents=True)
    with pytest.raises(ValueError, match='No elevation snapshots'):
        review.run_max(seed)
    for bad in (np.nan, np.inf, -np.inf):
        np.savez(folder/'t+0000.0.npz', elevation_m=[100., bad], time_myr=0.)
        with pytest.raises(ValueError, match='snapshot'):
            review.run_max(seed)


def test_missing_snapshot_directory_is_not_silently_ignored(tmp_path):
    fixtures(tmp_path, 'seed1001')
    other = tmp_path/'seed1002'
    other.mkdir()
    (other/'stats.json').write_text('{}')
    with pytest.raises(ValueError, match='No elevation snapshots'):
        review.main([str(tmp_path)])


def test_production_records_the_maximum_of_the_committed_surface(tmp_path):
    from planet_grid.sphere_graph import CubeSphere
    from planet_tectonics.plates import PlateSim
    from scripts.simulate_plates import save_snapshot, summary

    sim = PlateSim(CubeSphere(48), seed=7, t0=-1., params={'threads': 2, 'dt_myr': .5})
    seed = tmp_path/'seed7'
    rows, expected = [], []
    for step in range(3):
        if step:
            sim.step()
        st = sim.state()
        rows.append(summary(sim, st))
        expected.append((float(st['elevation_m'].max()), sim.t))
        assert rows[-1]['max_elevation_m'] == expected[-1][0]
        if step != 1:
            save_snapshot(seed/'snapshots', sim, st)
    stats = dict(years=1, params_effective=sim.p, series=rows, present=rows[-1])
    (seed/'stats.json').write_text(json.dumps(stats))
    assert review.run_max(seed) == max(expected)
