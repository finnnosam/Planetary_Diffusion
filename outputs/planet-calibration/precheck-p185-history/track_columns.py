"""Track modern continental columns back through the deforming model, in 10 Myr memory windows."""
from pathlib import Path
import sys
import time

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from scripts.historical_start import reconstruction

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p184-modern'))
from predict import setup

ROOT = OUTPUTS/'earth-history-185'


def window(model, points, start):
    import pygplates as pg
    # Unit thickness at the young end. Ratios cancel the arbitrary initial scale.
    span = model.reconstruct_geometry(points, float(start), oldest_time=float(start+10),
                                      youngest_time=float(start), time_increment=1.,
                                      initial_scalars={pg.ScalarType.gpml_crustal_thickness: [1.]*len(points)},
                                      deactivate_points=None)
    values, gaps, network = [], [], []
    for t in range(start, start+11):
        values.append(span.get_crustal_thicknesses(float(t), return_inactive_points=True))
        loc = span.get_topology_point_locations(float(t), return_inactive_points=True)
        gaps.append([v.not_located_in_resolved_topology() for v in loc])
        network.append([bool(v.located_in_resolved_network_deforming_region()) for v in loc])
    values = np.asarray(values, float)
    assert np.all(values[0] == 1.) and np.isfinite(values).all() and values.min() > 0
    # Row t is the *forward* log thickness ratio from t+1 Ma to t Ma.
    change = -np.diff(np.log(values), axis=0)
    points = span.get_geometry_points(float(start+10), return_inactive_points=True)
    assert len(points) == values.shape[1] and None not in points
    return points, change, np.asarray(gaps), np.asarray(network)


def main():
    import pygplates as pg
    ROOT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    sim, _, _ = setup(g)
    ix = np.flatnonzero(sim.world['cont'])
    rot, topo = reconstruction()
    model = pg.TopologicalModel(topo, rot, topological_snapshot_cache_size=2)
    points = [pg.PointOnSphere(*row) for row in g.xyz[ix]]
    for start in range(0, 250, 10):
        before = time.monotonic()
        path = ROOT/f'history-{start:03d}.npz'
        if path.exists():
            with np.load(path) as f:
                np.testing.assert_array_equal(f['ix'], ix)
                points = [pg.PointOnSphere(*row) for row in f['end']]
            continue
        points, change, gaps, network = window(model, points, start)
        end = np.array([p.to_xyz() for p in points])
        tmp = path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp, ix=ix, change=change, gaps=gaps, network=network, end=end)
        tmp.replace(path)
        print(start+10, 'Myr, seconds', round(time.monotonic()-before, 1),
              'network, gaps, strained', network.any(0).sum(), gaps.any(0).sum(),
              (abs(change) > 1e-10).any(0).sum(), flush=True)


if __name__ == '__main__':
    main()
