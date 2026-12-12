"""Small synthetic checks for the time atlas. No downloads or saved sweeps."""
import base64
import json

import numpy as np
import pytest

from scripts.earth_drift import AGES, model_stage, points, snapshot, stage
from scripts.earth_history import code, encode, reduce_grid, statistics, turnover, weights


def test_relative_motion_is_invariant_to_a_shared_rotation():
    xyz = points(60)
    rotation = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
    y = xyz@rotation
    one = stage(xyz, y, np.zeros(60), 80)
    assert one['coverage'] == .75
    assert one['travel_km'] > 1000
    assert one['separation_km'] < 1.e-9 and one['cross_km'] is None
    y[30:] = xyz[30:]
    two = stage(xyz, y, np.arange(60)//30, 60)
    assert two['different'] == pytest.approx(900/1770)
    assert two['cross_km'] > 1000
    assert two['cross_km']*two['different'] == pytest.approx(two['separation_km'])


def test_plate_stage_reads_the_parent_rotation_after_a_split(tmp_path):
    x = np.eye(3)
    for age, ids in [(10, [0, 0, 0]), (0, [0, 1, 0])]:
        path = snapshot(tmp_path, 1001, age)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(path, plate_id=ids, continental=np.ones(3, bool))
        table = [dict(id=0, Q=np.eye(3).tolist())]
        if age == 0:
            table.append(dict(id=1, Q=[[0, -1, 0], [1, 0, 0], [0, 0, 1]]))
        path.with_name(path.stem+'-plates.json').write_text(json.dumps(table))
    assert model_stage(tmp_path, 1001, 10, x, np.arange(3))['separation_km'] == 0
    r = model_stage(tmp_path, 1001, 10, x, np.arange(3), [dict(t=-4, plate=0, new_plate=1)])
    assert r['coverage'] == 1 and r['separation_km'] > 1000


def test_cell_area_and_shoreline_conventions():
    z = np.arange(72.).reshape(6, 12)
    reduced = reduce_grid(z, 3)
    assert reduced.shape == (2, 4)
    assert reduced[0, 0] == pytest.approx(np.average(z[:3, :3].mean(1), weights=weights(6)[:3, 0]))
    a = z > 20
    assert turnover(a, a) == 0 and turnover(a, ~a) == pytest.approx(100)
    assert turnover(a, z > 25) == turnover(z > 25, a)
    heights = np.array([-2., -.2, 0., .2, 6000.])
    restored = np.frombuffer(base64.b64decode(encode(heights)), dtype=np.uint8)
    np.testing.assert_array_equal(restored > code(0.), heights > 0)
    np.testing.assert_array_equal(restored, code(heights))
    assert code(0.) == 3


def test_extra_five_myr_maps_do_not_change_interval_weighting():
    frames = np.stack([np.array([[1., -1.]]) * (-1 if t % 10 else 1) for t in AGES])
    s = statistics(frames)
    assert len(s['stages']) == 25
    assert s['10'] == s['early'] == s['recent'] == s['last40'] == 0
    assert s['from_start'][AGES.index(5)] == pytest.approx(100)
