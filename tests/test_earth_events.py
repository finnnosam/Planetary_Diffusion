"""Small graph tests for the event probes. No historical assets required."""
from types import SimpleNamespace

import numpy as np
import pytest

from scripts.earth_event_atlas import main_water
from scripts.earth_event_branch import restrict_outlets
from scripts.earth_event_paths import find, previous, surfaces


def test_reader_history_crosses_only_a_recorded_move():
    moves = np.array([[11, 24], [90, 31]])
    keys = np.array([31, 1, 90, 90, -1, 91])
    np.testing.assert_array_equal(previous(keys, moves), [24, 1, 11, 11, -1, 91])
    np.testing.assert_array_equal(previous(keys, np.empty((2, 0))), keys)
    _, live = find(np.array([2, 31, 90]), keys)
    np.testing.assert_array_equal(live, [True, False, True, True, False, False])
    with pytest.raises(ValueError):
        previous(keys, np.array([[11, 24], [90, 90]]))


def test_sill_and_deep_false_outlet_are_distinct():
    g = SimpleNamespace(area=np.array([2., 1., 1., 1.]), size=4,
                        nbr=np.array([[1, -1], [0, 2], [1, 3], [2, -1]]))
    z = np.array([-3000., -1., 2., -200.])
    np.testing.assert_array_equal(surfaces(g, {'elevation_m': z})[1], [-3000., -1., 2., 2.])
    z[-1] = -1600.
    assert surfaces(g, {'elevation_m': z})[1][-1] == -1600.
    assert not main_water(z, g)[-1]
    seed = z < -1500.
    solve = restrict_outlets(lambda graph, heights, outlets: outlets.copy())
    np.testing.assert_array_equal(solve(g, z, seed), [True, False, False, False])
    z[2] = 0.
    assert main_water(z, g).all()
    np.testing.assert_array_equal(solve(g, z, seed), [True, False, False, False])
