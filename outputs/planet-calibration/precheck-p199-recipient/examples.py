"""Exact geometry checks before returning to historical retirements."""
from types import SimpleNamespace

import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.events import EventsMixin
from planet_tectonics.plate import Plate
from capacity import remap, distribute


def line(src, room, expected, edges=None):
    q = np.array(src)
    a = np.array(room)
    u = np.arange(len(a)-1 if edges is None else edges)
    ones = np.ones(len(u))
    mass = q[:, None]*np.arange(1., 7.)[None, :]
    out, info = distribute(q, a, mass, u, u+1, ones, ones)
    np.testing.assert_allclose(out[:, 0], expected)
    if np.all(q <= a):
        np.testing.assert_array_equal(out, mass)
    print('chain', q, out[:, 0], info)


def setup(g):
    s, b = (Plate(i, g.size, [0, 0, 1], 0) for i in [3, 8])
    sim = SimpleNamespace(g=g, owner=np.full(g.size, s.id),
                          _forward_nodes=lambda pl: np.arange(g.size), p=dict(arc_load_rule='reset'))
    return sim, s, b


def uniform(n):
    g = CubeSphere(n)
    sim, src, dst = setup(g)
    src.mask[:] = src.cont[:] = True
    src.thick[:] = 40000.
    rng = np.random.default_rng(731)
    for field in ('cold', 'rock', 'sed'):
        getattr(src, field)[:] = rng.random(g.size)
    k = np.arange(g.size)
    for angle in [0., .021, .63, 1.7]:
        j = nearest_nodes(g, g.xyz@rotation([1, -2, 3], angle).T)
        sh, _ = EventsMixin._merge_shares(sim, src, k, j, ~dst.mask, dst)
        info = remap(sim, src, k, j, dst, sh, True)
        np.testing.assert_allclose(sh['thick'][j], src.thick, rtol=1.e-8)
        for field in sh:
            np.testing.assert_allclose(g.area@sh[field][j], g.area@getattr(src, field), rtol=1.e-8)
        print(n, angle, 'ratio', info['max_ratio'], info['after_ratio'], 'km', info['travel_km'])


def stack():
    g = SimpleNamespace(size=4, area=np.ones(4), nbr=np.array([[1, -1], [0, 2], [1, 3], [2, -1]]),
                        dist=np.ones((4, 2)))
    sim, src, dst = setup(g)
    src.mask[:2] = src.cont[:2] = True
    src.thick[:2] = [20., 40.]
    dst.mask[1:] = dst.cont[1:] = True
    dst.thick[1:] = [10., 50., 45.]
    k, j = np.array([1]), np.array([0])
    sh, take = EventsMixin._merge_shares(sim, src, k, j, ~dst.mask[k], dst)
    assert not take[0] and sh['thick'][0] == 60.
    info = remap(sim, src, k, j, dst, sh, True)
    dst.thick[k] += sh['thick'][j]
    np.testing.assert_allclose(dst.thick[1:], [40., 80., 45.])
    print('stack', info)


if __name__ == '__main__':
    line([1., .5, .1], [1., .5, 2.], [1., .5, .1])
    line([0., 2., 0.], [1., 1., 1.], [.5, 1., .5])
    line([2., 0., 0., 0.], [.5, .5, 2., 1.], [.5, .5, 1., 0.])
    line([1.8, 0., 1.8], [1., 1., 1.], [1.2, 1.2, 1.2])
    line([0., 0., 4.], [1., 1., 1.], [0., 0., 4.], edges=1)
    stack()
    for n in [16, 48]:
        uniform(n)
