"""Test a single prime-meridian offset using only proxy crust and a shelf contour."""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid
from scripts.earth_history import equirect_nodes, reduce_grid, read_earth
from history import proxy
from shore import reading


def mismatch(z, c, a):
    shelf = z > -2000
    return np.array([100*(a*np.where(np.roll(shelf, shift, axis=1), 1-c, c)).sum()/a.sum()
                     for shift in range(-180, 180)])


def frame():
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    atlas = grid(180)
    a = atlas.area.reshape(180, 360)
    c = reduce_grid(proxy(g, 250)[idx], 4)
    z = read_earth(250)
    groups = [slice(None, 90), slice(90, None), slice(None)]
    err = [mismatch(z[r], c[r], a[r]) for r in groups]
    angles = [int(d.argmin()-180) for d in err]
    for i, j in enumerate([1, 0, 2]):
        print('fit and test', i, j, 'eastward shift', angles[i], 'error %',
              err[j][180], err[j][180+angles[i]], 'ratio', err[j][180+angles[i]]/err[j][180])
    for age in (250, 240, 230):
        ocean = 1-reduce_grid(proxy(g, age)[idx], 4)
        for mode in (False, True):
            dry = reading(read_earth(age).astype(float).ravel(), atlas, mode).reshape(180, 360) > 0
            x, y = [100*(a*np.roll(dry, shift, axis=1)*ocean).sum()/a.sum() for shift in (0, angles[-1])]
            print(age, 'marine' if mode else 'raw', 'area %', x, y, 'ratio', y/x)


if __name__ == '__main__':
    frame()
