"""Compare ten-Myr plate stages in six saved worlds with Müller et al. (2019).

The local v2.0 model and its age grids must be from the same release. This
calculation is independent of the PALEOMAP land maps in earth_history.py.
"""
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere

REFERENCE = OUTPUTS/'planet-calibration/sweep-20261211-174751/water_load_rule-displaced'
SEEDS = range(1001, 1007)
AGES = sorted(set(range(0, 251, 10)) | set(range(5, 40, 10)), reverse=True)
RADIUS = 6371.


def snapshot(arm, seed, age):
    return arm/f'seed{seed}/snapshots/t{-age:+07.1f}.npz'


def points(n):
    i = np.arange(n)
    z = 1.-2*(i+.5)/n
    lon = np.pi*(3.-np.sqrt(5.))*i
    r = np.sqrt(1.-z*z)
    return np.column_stack([r*np.cos(lon), r*np.sin(lon), z])


def distance(a, b):
    return 2*RADIUS*np.arcsin(np.minimum(1., .5*np.linalg.norm(a-b, axis=1)))


def stage(x, y, plates, total):
    """Each sample represents the same area. Include stationary pairs in the mean."""
    if len(x) < 2 or not np.isfinite(y).all():
        raise ValueError('Missing or invalid plate samples')
    i, j = np.triu_indices(len(x), 1)
    delta = np.abs(distance(x[i], x[j])-distance(y[i], y[j]))
    other = plates[i] != plates[j]
    return dict(coverage=len(x)/total, samples=len(x), travel_km=float(distance(x, y).mean()),
                separation_km=float(delta.mean()), different=float(other.mean()),
                cross_km=float(delta[other].mean()) if other.any() else None)


def model_stage(arm, seed, age, xyz, idx, events=None):
    def rotations(t):
        path = snapshot(arm, seed, t).with_name(f't{-t:+07.1f}-plates.json')
        return {p['id']: np.asarray(p['Q']) for p in json.loads(path.read_text())}
    old, new = rotations(age), rotations(age-10)
    reverse = events is not None
    if reverse:
        for event in events:
            if -age < event['t'] <= 10-age and 'new_plate' in event and event['plate'] in old:
                old[event['new_plate']] = old[event['plate']]
        old, new = new, old
    with np.load(snapshot(arm, seed, age-10 if reverse else age)) as data:
        pid, cont = data['plate_id'][idx], data['continental'][idx]
    keep = cont & np.isin(pid, list(old.keys() & new.keys()))
    x, ids = xyz[keep], pid[keep]
    y = np.empty_like(x)
    for k in np.unique(ids):
        m = ids == k
        y[m] = (x[m]@old[k])@new[k].T
    return stage(x, y, ids, int(cont.sum()))


def earth_stages(xyz, reverse=False):
    import h5py
    import pygplates as pg

    root = DATA/'Muller2019'
    name = 'Muller_etal_2019_PlateMotionModel_v2.0_Tectonics_Updated'
    src = root/name/name/'SimplifiedFiles'
    rot = pg.RotationModel(str(src/'Muller_etal_2019_CombinedRotations.rot'))
    topo = pg.FeatureCollection(str(src/'Muller_etal_2019_PlateBoundaries_DeformingNetworks.gpmlz'))
    grid = 'Muller_etal_2019_Tectonics_v2.0_netCDF'
    lat = np.degrees(np.arcsin(xyz[:, 2]))
    lon = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0]))
    if reverse:
        tm = pg.TopologicalModel(topo, rot)
    for age in range(240 if reverse else 250, -1 if reverse else 0, -10):
        with h5py.File(root/grid/grid/f'Muller_etal_2019_Tectonics_v2.0_AgeGrid-{age}.nc') as f:
            def index(axis, coord):
                a = f[axis][:]
                return np.rint((coord-a[0])/(a[1]-a[0])).astype(int)
            floor = f['z'][:][index('lat', lat), index('lon', lon)]
        cont = ~np.isfinite(floor) | (floor < 0.) | (floor > 1000.)
        if reverse:
            span = tm.reconstruct_geometry([tuple(x) for x in xyz[cont]], float(age),
                                           oldest_time=float(age+10), youngest_time=float(age),
                                           deactivate_points=None)
            moved = span.get_geometry_points(float(age+10), return_inactive_points=True)
            valid = np.array([p is not None for p in moved])
            a = xyz[cont][valid]
            b = np.array([p.to_xyz() for p in moved if p is not None])
            i, j = np.triu_indices(len(a), 1)
            delta = np.abs(distance(a[i], a[j])-distance(b[i], b[j]))
            yield dict(age=age+10, coverage=float(valid.mean()), separation_km=float(delta.mean()))
            continue
        resolved = []
        pg.resolve_topologies(topo, rot, resolved, float(age))
        rigid = [r for r in resolved if isinstance(r, pg.ResolvedTopologicalBoundary)]
        part = pg.PlatePartitioner(rigid, rot, pg.SortPartitioningPlates.by_partition_type_then_plate_area)
        xs, ys, ids, rotations = [], [], [], {}
        for x in xyz[cont]:
            p = pg.PointOnSphere(*x)
            feature = part.partition_point(p)
            if feature is None:
                continue
            k = feature.get_feature().get_reconstruction_plate_id()
            if k not in rotations:
                rotations[k] = rot.get_rotation(float(age-10), k, float(age),
                                                use_identity_for_missing_plate_ids=False)
            if rotations[k] is not None:
                xs.append(x)
                ys.append((rotations[k]*p).to_xyz())
                ids.append(k)
        yield dict(age=age, **stage(np.asarray(xs), np.asarray(ys), np.asarray(ids), int(cont.sum())))


def compare(arm, out, n=2400):
    xyz = points(n)
    idx = nearest_nodes(CubeSphere(217), xyz)
    results = {'Earth': list(earth_stages(xyz))}
    for seed in SEEDS:
        results[str(seed)] = [dict(age=t, **model_stage(arm, seed, t, xyz, idx)) for t in range(250, 0, -10)]
    (out/'motion.json').write_text(json.dumps(results, indent=2, allow_nan=False))
    for name, rows in results.items():
        print(name, 'minimum coverage', round(min(s['coverage'] for s in rows), 3))
        for label, part in [('all', rows), ('early', rows[:10]), ('recent', rows[-4:])]:
            print(label, *(f'{k}={np.mean([r[k] for r in part if r[k] is not None]):.2f}'
                            for k in ('separation_km', 'travel_km', 'cross_km', 'different')))
    return results


if __name__ == '__main__':
    import sys
    compare(REFERENCE, Path(sys.argv[1]))
