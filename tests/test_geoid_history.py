"""Historical gravity input checks that need no downloaded data."""
import numpy as np

from planet_tectonics import mantle_flow as mf
from scripts import geoid_history as hist


def test_geoid_orientation_and_normalization():
    # A tilted degree-two field with both sine and cosine terms. Check
    # independently located points, including both sides of the date line.
    def signal(x, y, z):
        return 10*x*y + 4*y*z - 3*x*z + 2*(x*x-y*y) + 7*(3*z*z-1)

    lat = np.radians(hist.LAT)[:, None]
    lon = np.radians(hist.LON)[None, :]
    grid = signal(np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat))
    a = hist.coefficients(grid)
    points = np.stack([hist.xyz(lon, lat) for lon, lat in
                       [(0, 90), (160, -27), (-42, 35), (179, 59), (-179, -64), (43, 0)]])
    np.testing.assert_allclose(mf.synthesis(a, hist.L, points), signal(*points.T), atol=1.e-10, rtol=0.)
    np.testing.assert_allclose(a[mf.alm_l(hist.L) != 2], 0., atol=1.e-10)


def test_inverse_mantle_rotation_and_north_pole():
    pole = hist.north_pole({'lon': 0., 'lat': 0.}, (np.array([0.,0.,1.]), np.pi/2))
    np.testing.assert_allclose(pole, [0.,1.,0.], atol=1.e-14)


def test_modern_score_excludes_unscored_degrees():
    a = np.zeros_like(mf.alm_l(hist.L), dtype=complex)
    a[2] = 12.5
    a[mf.alm_index(8, 6, hist.L)] = 1+2j
    b = a.copy()
    b[[0, 1, 9, 31]] = 400.
    stats = hist.comparison(-b, a)
    np.testing.assert_allclose([stats['correlation'], stats['amplitude_ratio'],
                                stats['variance_reduction']], [-1., 1., -3.])
