"""Geometric tests with no deformation, loading or topography solver."""
from types import SimpleNamespace

import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from balance import balance


def chain():
    # 3 sites in a line. The middle cell drains into both neighbours.
    g = SimpleNamespace(size=3, area=np.ones(3), nbr=np.array([[1, -1], [0, 2], [1, -1]]), dist=np.ones((3, 2)))
    v = np.array([[10., 2.], [22., 0.], [4., 4.]])
    out, _ = balance(g, np.array([1., 0., 1.]), np.ones(3, bool), v)
    np.testing.assert_allclose(out, [[21., 2.], [0., 0.], [15., 4.]])
    out, _ = balance(g, np.array([1., 0., 0.]), np.array([True, False, True]), v)
    np.testing.assert_allclose(out, [[14., 6.], [0., 0.], [0., 0.]])
    try:
        balance(g, np.zeros(3), np.ones(3, bool), v)
    except ValueError as exc:
        assert 'receiver' in str(exc)
    else:
        raise AssertionError('Silent loss')


def sphere(n):
    g = CubeSphere(n)
    rng = np.random.default_rng(4201)
    v = np.column_stack([np.ones(g.size), rng.random((g.size, 4))])
    donors = np.ones(g.size, bool)
    a = g.area
    out, _ = balance(g, a, donors, v)
    np.testing.assert_array_equal(out, v)
    for angle in [.021, .63, 1.7]:
        match = nearest_nodes(g, g.xyz@rotation([1, -2, 3], angle).T)
        read = np.bincount(match, weights=a, minlength=g.size)
        out, info = balance(g, read, donors, v)
        np.testing.assert_allclose(out[match, 0], 1., rtol=1e-6)
        np.testing.assert_allclose(read@out, a@v, rtol=1e-9)
        print(n, angle, 'uniform, nearest and balanced', info['amplification'], out[match, 0].max(),
              'mean travel, km', info['nearest'], info['travel'])


if __name__ == '__main__':
    chain()
    for n in [16, 48]:
        sphere(n)
