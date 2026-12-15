"""Check pass 209 starts and isolate the first active slab step on prescribed Earth."""
import copy
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import readings, reduce_grid
from planet_tectonics.plates import PlateSim
from scripts.earth_replay import restored, rotations, prescribe
from scripts.preview_plates import DEVELOPMENT


def check(sim):
    m = sim.mantle
    z = sim._surface[1]
    assert np.isfinite(z).all()
    np.testing.assert_allclose(np.maximum(-z, 0.)@sim.g.area/1e9, sim.p['water_volume_km3'], rtol=1.e-7)
    np.testing.assert_array_equal(sim.state()['dynamic_topography_air_m'],
                                  (m.flow.h_air+m.swells(sim.t)).astype(np.float32))
    return z


def main():
    g = CubeSphere(217)
    for seed in DEVELOPMENT:
        sim = PlateSim(g, seed=seed, params={'threads': 2})
        z = check(sim)
        assert not np.any(sim.mantle.flow.h_air)
        print(seed, 'peak m', round(z.max()))
        assert z.max() <= 8850., seed  # Same peak warning as Earth Start.
        del sim
    out = Path('outputs/earth-start-209')
    sim, meta = restored(out, None, True)
    idx = equirect_nodes(sim.g, 720)
    maps = np.load(out/'prescribed.npy')
    series = rotations(meta['initial_ids'])
    previous = False
    for i in range(11):
        if i:
            prescribe(sim, series[i-1])
            sim.step()
        z = check(sim)
        grid = reduce_grid(z.astype(np.float32)[idx], 4)
        np.testing.assert_array_equal(grid, maps[i])
        h = sim.mantle.flow.h_air
        rms = np.sqrt(np.average(h**2, weights=sim.g.area))
        print(250-i, 'slab RMS m', round(rms, 2), 'land median m', round(readings(grid)['raw']['median_m']))
        if not previous and rms > 0:
            # Hold the post-step column and original loading sea fixed. Re-solve for the same water.
            test = copy.copy(sim)
            test.sea_level = sim.loading_sea_level
            np.testing.assert_array_equal(test.surface()[0], z)
            test.dyn = test.mantle.swells(test.t)
            bare, _, sea = test.surface()
            np.testing.assert_allclose(np.maximum(-bare, 0.)@sim.g.area/1e9, sim.p['water_volume_km3'], rtol=1.e-7)
            no_flow = reduce_grid(bare.astype(np.float32)[idx], 4)
            print('same surface without slab support, median m', round(readings(no_flow)['raw']['median_m']),
                  'sea difference m', round(sim.sea_level-sea, 2))
        previous = rms > 0
    assert previous


if __name__ == '__main__':
    main()
