"""Small deterministic checks of private initial-condition experiments."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from scripts.earth_history import COLORS, code
from scripts.historical_start import HistoricalSim, perturb
from scripts.origin_report import mask_difference, motion_summary
from scripts.plate_origins import monitor


def test_perturbations_are_exactly_opposite_and_relative():
    v = np.array([[1., -2., 3.], [8., 0., 0.], [0., 0., 0.]])
    np.testing.assert_array_equal(perturb(v, 0), v)
    for i in (1, 3, 5):
        a, b = perturb(v, i), perturb(v, i+1)
        np.testing.assert_allclose(a+b, 2*v)
        np.testing.assert_allclose(np.linalg.norm(a-v, axis=1), .01*np.linalg.norm(v, axis=1))
    assert not np.array_equal(perturb(v, 1), perturb(v, 3))
    with pytest.raises(ValueError):
        perturb(v, 7)


def test_historical_starts_share_material_but_not_motion():
    g = CubeSphere(32)
    owner = (g.xyz[:, 1] < 0.).astype(int)
    age = np.where(g.xyz[:, 0] > .3, np.nan, 70.)
    v = np.array([[1., 0., 0.], [-1., 0., 0.]])
    data = dict(owner=owner, ages=age, velocity=v)
    a, b = (HistoricalSim(g, data, member) for member in (0, 1))
    np.testing.assert_array_equal(a.owner, owner)
    np.testing.assert_array_equal(a.state()['ocean_age_myr'], age)
    np.testing.assert_array_equal(a.state()['continental'], np.isnan(age))
    assert a.rng.bit_generator.state == b.rng.bit_generator.state
    for k, field in a.state().items():
        np.testing.assert_array_equal(field, b.state()[k])
    for i, pl in enumerate(a.plates):
        np.testing.assert_allclose(pl.axis*pl.speed, v[i])
        assert not np.array_equal(pl.axis, b.plates[i].axis)
    a.step()
    assert monitor(a, a.state())['minimum'] >= 0.
    st = a.state()
    st['crust_thickness_m'][0] = -1.
    with pytest.raises(ValueError, match='Invalid column'):
        monitor(a, st)


def test_summary_includes_same_plate_pairs_and_uses_global_area():
    rows = [dict(separation_km=0., different=0., coverage=1., travel_km=30.)]*10
    rows += [dict(separation_km=80., different=.5, coverage=.9, travel_km=100.)]*15
    summary = motion_summary(rows)
    assert summary['motion'] == 48 and summary['conditional'] == 160
    assert summary['early'] == 0 and summary['recent'] == 80
    assert mask_difference(np.array([1, 0]), np.array([0, 0]), np.array([1., 3.])) == 25


def test_history_shades_use_standard_lowlands():
    from scripts.simulate_plates import MAP_STOPS_M
    stops = dict(MAP_STOPS_M)
    assert COLORS[code(0)] == stops[-150]
    assert COLORS[code(1)] == stops[0]
    assert COLORS[code(350)] == stops[400]
    assert COLORS[code(750)] == '#cfcd92'
    assert COLORS[code(1300)] == stops[1300] == '#c5a881'
