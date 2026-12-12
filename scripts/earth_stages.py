"""Rasterize Müller stage ownership and network velocities for a historical replay."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from scripts.historical_start import reconstruction


@lru_cache(maxsize=1)
def inputs():
    import pygplates as pg

    g = CubeSphere(217)
    return g, [pg.PointOnSphere(*x) for x in g.xyz], *reconstruction()


def field(job):
    import pygplates as pg

    out, age = job
    g, points, model, features = inputs()
    s = pg.TopologicalSnapshot(features, model, float(age))
    loc = s.get_point_locations(points)
    owner = np.full(g.size, -1, np.int32)
    net = []
    for i, item in enumerate(loc):
        boundary = item.located_in_resolved_boundary()
        if boundary:
            owner[i] = boundary.get_feature().get_reconstruction_plate_id()
        elif item.located_in_resolved_network():
            net.append(i)
    net = np.array(net, np.int32)
    v = s.get_point_velocities([points[i] for i in net], velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,
                               earth_radius_in_kms=g.radius/1e3) if len(net) else []
    velocity = np.array([x.to_xyz() if x is not None else [np.nan]*3 for x in v]).reshape(-1, 3)
    ids, vectors, missing = [], [], []
    for k in np.unique(owner[owner >= 0]):
        r = model.get_rotation(float(age-1), int(k), float(age), use_identity_for_missing_plate_ids=False)
        if r is None:
            missing.append(k)
            continue
        pole, angle = r.get_euler_pole_and_angle()
        axis = np.asarray(pole.to_xyz())
        matrix = np.column_stack([(r*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])
        np.testing.assert_allclose(rotation(axis, angle), matrix, atol=1e-9, rtol=0)
        ids.append(k)
        vectors.append(axis*angle)
    path = out/f'{age:03d}.npz'
    with path.with_suffix('.tmp').open('wb') as f:
        np.savez_compressed(f, age=age, ids=ids, omega=vectors, owner=owner, network=net,
                            velocity=velocity, missing=np.asarray(missing, np.int32))
    path.with_suffix('.tmp').replace(path)
    return age, len(ids), len(net), len(missing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=5)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = [(args.out, t) for t in range(240, 0, -1) if not (args.out/f'{t:03d}.npz').exists()]
    with ProcessPoolExecutor(args.workers) as pool:
        for result in pool.map(field, jobs):
            print(*result, flush=True)


if __name__ == '__main__':
    main()
