"""Pass 168. Split the raw interior deficit on saved development maps."""
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo, _ring_extrema


def factors(z, geo, shift=0.):
    """Four dry rings, then relief under 300 m, then centre below 500 m."""
    a = geo.g.area
    lo, hi, ok = _ring_extrema(z, geo.valid, geo.nb, 4)
    land = (z > shift) & geo.valid
    dry = ok & (lo > shift)
    flat = dry & (hi-lo < 300.)
    areas = np.array([a[m].sum() for m in (land, dry, flat, flat & (z < 500.+shift))])
    return areas[1:]/areas[:-1]


def split(a, b):
    """Average contributions to the product over all six substitution orders."""
    changes = np.zeros(3)
    for order in permutations(range(3)):
        x = a.copy()
        for i in order:
            before = x.prod()
            x[i] = b[i]
            changes[i] += (x.prod()-before)/6
    np.testing.assert_allclose(changes.sum(), b.prod()-a.prod(), atol=1.e-12)
    return changes


def read(folder, seed, t):
    with np.load(folder/f'seed{seed}/snapshots/t{t:+07.1f}.npz') as d:
        return d['elevation_m'].astype(float), float(d['sea_level_m'])


def main(folder):
    g = CubeSphere(217)
    geo = Geo(g)
    ref = json.loads((folder/'reviews/geography.json').read_text())
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
        earth = factors(d['elevation_m'].astype(float), Geo(g, ~ice_mask(g)))
    np.testing.assert_allclose(100*earth.prod(), ref['earth']['lowflat4'])
    print('Earth, % dry, % flat given dry, % low given both', 100*earth)
    rows = []
    for seed in range(1001, 1007):
        samples = []
        for t in range(-40, 1, 5):
            za, sa = read(folder/'arc_load_rule-reset', seed, t)
            zb, sb = read(folder/'arc_load_rule-carry', seed, t)
            a, b = factors(za, geo), factors(zb, geo)
            a_new, b_old = factors(za, geo, sb-sa), factors(zb, geo, sa-sb)
            water = ((a_new.prod()-a.prod())+(b.prod()-b_old.prod()))/2
            terrain = (split(a, b_old)+split(a_new, b))/2
            np.testing.assert_allclose(water+terrain.sum(), b.prod()-a.prod(), atol=1.e-12)
            samples.append(np.r_[a, b, a.prod(), b.prod(), water, terrain, split(a, b), split(a, earth)])
        row = 100*np.mean(samples, axis=0)
        for i, name in enumerate(['reset', 'carry']):
            np.testing.assert_allclose(row[6+i], ref['arc_load_rule-'+name][f'seed{seed}']['window']['lowflat4'])
        rows.append(row)
    for label, x in zip(('dry', 'flat|dry', 'low|flat,dry', 'new dry', 'new flat|dry', 'new low|flat,dry',
                         'reset', 'carry', 'waterline', 'terrain dry', 'terrain flat', 'terrain low',
                         'all dry', 'all flat', 'all low', 'to Earth dry', 'to Earth flat', 'to Earth low'),
                        np.array(rows).T):
        print(f'{label:14} {x.mean():7.3f}', np.round(x, 3))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
