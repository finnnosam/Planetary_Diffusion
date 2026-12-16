import numpy as np

from compare225 import classes, delta, sample_dates


def test_forward_time_has_decreasing_ma_and_no_extrapolation():
    curve = (np.array([1, 5, 10]), np.array([-20, 15, 5]))
    assert delta(curve, 10, 5) == 10
    assert delta(curve, 5, 0) is None
    assert delta(curve, 11, 5) is None


def test_cao_bin_edge_does_not_count_twice():
    np.testing.assert_array_equal(sample_dates(29, 20), [25])
    np.testing.assert_array_equal(sample_dates(20, 11), [15, 20])
    np.testing.assert_array_equal(sample_dates(28.1, 20.44), [25])


def test_ambiguous_sites_change_support_and_ice_is_excluded():
    flags = np.array([0, 1, 2, 4, 5, 6, 8, 12])
    ok, sea = classes(flags, False)
    np.testing.assert_array_equal(ok, [0, 1, 1, 1, 1, 1, 0, 0])
    np.testing.assert_array_equal(ok & sea, [0, 0, 0, 1, 0, 0, 0, 0])
    np.testing.assert_array_equal(classes(flags, True)[0], [0, 1, 1, 1, 0, 0, 0, 0])
