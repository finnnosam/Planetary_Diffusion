"""Distance of missed reconstructed land to the nearest simulated continental node."""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_earth.reference import ice_mask
from planet_reviews.atlas_terrain import grid
from planet_landscape.graph_landscape import distance_to
from scripts.earth_history import equirect_nodes, reduce_grid, read_earth
from history import inputs, proxy, AGES
from shore import reading, regions
from modern import earth


def main():
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    result = {}
    for t in [*AGES, None]:
        c, h, z = inputs(g, idx, t or 0)
        old = proxy(g, t or 0)
        near = distance_to(c, g.nbr, g.dist, 301e3)
        mask = old & ~c
        tests = [mask, mask & (near > 100e3), mask & (near > 300e3),
                 mask & (near > 300e3) & regions(g, old)['interior']]
        if t is None:
            ref = earth(g)[0].astype(float)
            sim, graph, a = h, g, g.area*(~ice_mask(g))
        else:
            ref = read_earth(t).astype(float).ravel()
            sim, graph = z.ravel(), grid(180)
            a = graph.area
            tests = [reduce_grid(m[idx], 4).ravel() for m in tests]
        for mode in ('raw', 'marine'):
            lost = (reading(ref, graph, mode == 'marine') > 0) & (reading(sim, graph, mode == 'marine') <= 0)
            result[t, mode] = np.array([100*(a*test)[lost].sum()/a.sum() for test in tests])
    for mode in ('raw', 'marine'):
        for label, values in [('history', np.mean([result[t, mode] for t in AGES], axis=0)),
                              ('modern', result[None, mode])]:
            print(mode, label, 'area pp', np.round(values, 3), 'fraction %', np.round(values/values[0]*100, 1))


if __name__ == '__main__':
    main()
