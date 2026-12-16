import numpy as np
from vertical226 import sea_change, summarize


def test_modern_datum_without_extrapolating_across_the_gap():
    curve = np.array([1., 2., 5.]), np.array([-8., 10., 20.])
    assert sea_change(curve, 5, 2) == -10
    assert sea_change(curve, 5, 0) == -20
    assert sea_change(curve, 5, 0.5) is None


def test_sea_correction_and_required_change():
    fields = dict(earth_relative=np.array([-20., -10., 5.]),
                  native_ground=np.array([-90., -70., 50.]),
                  map_ground=np.array([-80., -60., 40.]))
    result = summarize(fields, np.array([1., 3., 1.]), dict(Miller=4., Haq=20.))
    assert result['earth_relative'] == -9.
    assert result['Miller_ground'] == -5.
    assert result['Haq_ground_median'] == 10.
    assert result['sea_for_native_match'] == -41.
    assert result['sea_for_map_match'] == -35.


def test_uniform_sea_change_cancels_between_regions():
    def inferred(h):
        x = np.array(h)
        return summarize(dict(earth_relative=x, native_ground=x, map_ground=x),
                         np.ones(2), dict(Miller=-32., Haq=17.))
    a, b = inferred([13., 24.]), inferred([40., 15.])
    for k in ['earth_relative', 'Miller_ground', 'Haq_ground']:
        assert a[k] - b[k] == -9.
