"""Small exact cases independent of historical files or a particular simulation."""
from types import SimpleNamespace
import numpy as np
from delivery import patch_size
from front import pool_volume, local_volume


def check():
    # Three adjacent continental deposits. The second has no hinterland.
    n = 8
    g = SimpleNamespace(size=n, radius=6371e3, area=np.ones(n), xyz=np.ones((n, 3))/np.sqrt(3),
                        nbr=np.array([[1, 3, -1], [0, 2, -1], [1, 4, -1], [0, 5, -1],
                                      [2, 6, -1], [3, -1, -1], [4, 7, -1], [6, -1, -1]]))
    owner = np.array([0]*6+[1, 1])
    cont = np.array([True]*7+[False])
    np.testing.assert_array_equal(patch_size(cont, owner, g.nbr), [6]*6+[1, 0])
    v = np.array([3., 1., 4., 0., 0., 0., 5., 2.])
    labels = np.array([0, 1, 2, 0, 2, 0, 6, 7])
    d = np.zeros(n)
    old = np.array([1., 1., 2., 1., 2., 1., 5., 2.])
    shared, _ = pool_volume(g, owner, cont, v, old, labels, d)
    np.testing.assert_allclose(shared, [8/6]*6+[5., 2.])
    a, b, c = 3/4, 1/6, 4/3
    local, _ = local_volume(g, owner, cont, v, old, labels, d)
    np.testing.assert_allclose(local, [a+b, a+b+c, b+c, a+b, b+c, a+b, 5., 2.])
    # Exchange between nodes 0 and 2 would violate the local rule.
    assert local[0] < shared[0] and local[2] > shared[2]
    # A constant thickness must remain stationary under reciprocal exchange.
    flat = np.array([1.]*6+[5., 2.])
    constant = np.bincount(labels, weights=flat, minlength=n)
    for hidden in ([], [1], [3, 4], list(range(n))):
        mask = np.isin(np.arange(n), hidden)
        steady, _ = local_volume(g, owner, cont, constant, flat, labels, d, unread=mask)
        np.testing.assert_allclose(steady, flat)
        split, _ = local_volume(g, owner, cont, v, old, labels, d, unread=mask)
        np.testing.assert_array_equal(split[mask], old[mask])
        np.testing.assert_allclose(split.sum(), v.sum())
        np.testing.assert_array_equal(split[6:], old[6:])
        assert split.min() >= 0
    # Sharing across a nonuniform profile must conserve volume.
    for x in [shared, local]:
        np.testing.assert_allclose(x.sum(), v.sum())
        np.testing.assert_array_equal(x[6:], v[6:])
    # Compare the vectorized reciprocal exchange with explicit pair fluxes
    # on a curved grid, including variable areas, mixed types and blocked cells.
    from planet_grid.sphere_graph import CubeSphere
    sphere = CubeSphere(16)
    rng = np.random.default_rng(177)
    n = sphere.size
    owner = (sphere.xyz[:, 0] < 0).astype(int)
    cont = sphere.xyz[:, 1] < 0
    for _ in range(8):
        v = rng.uniform(0, 50, n)*sphere.area
        v[rng.random(n) < .25] = 0
        blocked = rng.random(n) < .2
        pairs = []
        cap = sphere.area.copy()
        for i in np.flatnonzero((v > 0) & ~blocked):
            for j in set(sphere.nbr[i]):
                if j <= i or blocked[j] or not v[j] or owner[i] != owner[j] or cont[i] != cont[j]:
                    continue
                pairs.append((i, j))
                cap[i] += sphere.area[j]
                cap[j] += sphere.area[i]
        expected = v.copy()
        for i, j in pairs:
            flux = (v[i]*sphere.area[j]-v[j]*sphere.area[i])/max(cap[i], cap[j])
            expected[i] -= flux
            expected[j] += flux
        got, _ = local_volume(sphere, owner, cont, v, v, np.arange(n), np.zeros(n), unread=blocked)
        np.testing.assert_allclose(got, expected, rtol=1e-12)
    print('Passed geometry, volume, adjacency, plate and crust-type checks')


if __name__ == '__main__':
    check()
