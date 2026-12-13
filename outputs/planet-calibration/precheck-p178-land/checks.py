"""Check the shoreline search against direct independent marine and raw classifications."""
import numpy as np
from planet_reviews.atlas_terrain import grid
from shore import lines, flood_levels, MARINE_SEED_M, reading


def test():
    g = grid(6)
    rng = np.random.default_rng(178)
    for _ in range(10):
        z = rng.uniform(-3000., 1500., size=g.area.size)
        z[0] = -9000
        target = rng.random(len(z)) < .4
        weight = g.area.copy()
        weight[1:4] = 0.
        for marine in [False, True]:
            levels = flood_levels(z, g.nbr, -MARINE_SEED_M) if marine else z
            bounds = np.unique(np.concatenate((z, z-MARINE_SEED_M)))
            mid = (bounds[:-1]+bounds[1:])/2
            options = lines(levels, target, weight)
            def scores(shift):
                dry = reading(z-shift, g, marine) > 0
                np.testing.assert_array_equal(dry, levels > shift)
                return abs(weight[dry].sum()-weight[target].sum()), weight[dry != target].sum()
            errors = np.array([scores(x) for x in mid if x > -7000 and x < z.max()])
            for j, k in enumerate(('matched', 'best')):
                assert scores(options[k])[j] <= errors[:, j].min()+1e-6
    print('Verified ten raw and marine waterline scans including masked cells.')


if __name__ == '__main__':
    test()
