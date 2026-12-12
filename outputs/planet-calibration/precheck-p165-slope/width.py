"""Width of thick roots against Earth on two grids. Run from repo root on the development sweep."""
import argparse
import sys
from pathlib import Path

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_tectonics.graphops import components

sys.path.insert(0, str(Path(__file__).parent.parent/'precheck-p82-stepback'))
from common import earth, graph, run_params


def shape(g, mask):
    """Area and largest component (million km²), maximum inward distance (km)."""
    if not mask.any():
        return np.zeros(3)
    labels = components(mask, g.nbr)
    area = np.bincount(labels[mask], weights=g.area[mask])/1e12
    nb = g.nbr
    # Only exterior nodes touching the region can be nearest. Avoid a heap of all ocean cells.
    outside = np.zeros(g.size, bool)
    near = nb[mask]
    outside[near[near >= 0]] = True
    distance = distance_to(outside & ~mask, nb, g.dist)
    return np.array([area.sum(), area.max(), distance[mask].max()/1000.])


class Width:
    def __init__(self, fine):
        self.fine = fine
        self.coarse = CubeSphere(91)
        self.index = nearest_nodes(self.coarse, fine.xyz)

    def average(self, v, valid):
        w = self.fine.area[valid]
        index = self.index[valid]
        total = np.bincount(index, weights=w, minlength=self.coarse.size)
        weighted = np.bincount(index, weights=w*v[valid], minlength=self.coarse.size)
        return np.divide(weighted, total, out=np.zeros_like(total), where=total > 0.)

    def grids(self, t, z, cont, valid):
        # Assign a coarse cell to the domain when at least half its sampled area qualifies.
        all_area = np.ones_like(valid)
        coarse_land = self.average(valid, all_area) >= .5
        coarse_cont = self.average(cont & valid, all_area) >= .5
        coarse_t = self.average(t, cont & valid)
        coarse_z = self.average(z, valid)
        yield self.fine, t, z, cont & valid, valid
        yield self.coarse, coarse_t, coarse_z, coarse_cont, coarse_land

    def read(self, t, z, cont, valid):
        rows = []
        for g, thick, height, rock, ok in self.grids(t, z, cont, valid):
            for km in (55, 60, 65):
                rows.append(shape(g, rock & (thick >= km*1e3)))
            rows.append(shape(g, ok & (height >= 4000.)))
        return np.array(rows)

    def seed(self, path):
        rows = []
        for time in range(-40, 1, 5):
            with np.load(path/'snapshots'/f't{time:+07.1f}.npz') as d:
                rows.append(self.read(d['crust_thickness_m'], d['elevation_m'], d['continental'],
                                      np.ones(self.fine.size, bool)))
        return np.mean(rows, axis=0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    sweep = parser.parse_args().sweep
    width = Width(graph())
    e = earth(run_params(sweep/'flow_slope-uniform'/'seed1001'))
    reference = width.read(e['Tc'], e['z'], e['cont'], ~e['ice'])
    arms = [np.array([width.seed(sweep/f'flow_slope-{rule}'/f'seed{s}') for s in range(1001, 1007)])
            for rule in ('uniform', 'column')]
    print('Total area, largest area (million km2), max inward distance (km).')
    print('grid field    Earth                 uniform               column')
    for i in range(8):
        name = ('T55', 'T60', 'T65', 'z4')[i % 4]
        print(217 if i < 4 else ' 91', name.ljust(5),
              '    '.join('%5.2f  %5.2f  %4.0f' % tuple(row) for row in
                          [reference[i], *(a.mean(axis=0)[i] for a in arms)]))
        if name == 'T60':
            for a in arms:
                print('          by seed', *(f'{v:.0f}' for v in a[:, i, 2]))
