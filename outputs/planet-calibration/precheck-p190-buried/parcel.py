"""Trace a rigid, unfolded continuation of oceanic plate back onto dated seafloor."""
from pathlib import Path
import sys

import h5py
import numpy as np
import pygplates as pg

from planet_earth.bird import lonlat
from planet_grid.paths import DATA, OUTPUTS

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p189-incoming'))
from incoming import OUT as PROFILES, R, offsets
from paths import reconstruction, without_slabs

OUT = OUTPUTS/'earth-buried-190'
GRID = 'Muller_etal_2019_Tectonics_v2.0_netCDF'
PLATE = dict(sam=911, cam=909)


def floor(t, xyz):
    path = DATA/'Muller2019'/GRID/GRID/f'Muller_etal_2019_Tectonics_v2.0_AgeGrid-{t}.nc'
    with h5py.File(path) as f:
        x, y, z = (f[k][:] for k in ['lon', 'lat', 'z'])
    lon, lat = lonlat(xyz.reshape(-1, 3))
    assert z.shape == (len(y), len(x))
    def index(a, v):
        j = np.rint((v-a[0])/(a[1]-a[0])).astype(int)
        assert np.max(abs(a[j]-v)) <= .051
        return j
    value = z[index(y, lat), index(x, lon)]
    assert not ((value < 0) | (value > 1000)).any()
    return value.reshape(xyz.shape[:-1])


def plate(snapshot, pid):
    return [p for p in snapshot.get_resolved_topologies()
            if isinstance(p, pg.ResolvedTopologicalBoundary)
            and p.get_feature().get_reconstruction_plate_id() == pid]


def membership(polygons, xyz):
    points = [pg.PointOnSphere(*v) for v in xyz.reshape(-1, 3)]
    flag = np.array([any(p.get_resolved_boundary().is_point_in_polygon(x) for p in polygons)
                     for x in points])
    return points, flag.reshape(xyz.shape[:-1])


def sample(key, model):
    pid = PLATE[key]
    rot = model.get_rotation_model()
    with np.load(PROFILES/f'{key}.npz') as f:
        t = dict(f)
    xyz = offsets(t['x'], t['normal'], [300., 350., 400.])
    offshore = offsets(t['x'], t['normal'], -np.arange(100, 301, 10))
    off_age = floor(0, offshore)
    _, off_ok = membership(plate(model.topological_snapshot(0.), pid), offshore)
    off_age[~off_ok] = np.nan
    age0 = np.full(len(xyz), np.nan)
    ok = np.isfinite(off_age).sum(1) >= 11
    age0[ok] = np.nanmedian(off_age[ok], axis=1)
    inside, age, distance, move, kinds = [], [], [], [], []
    for k in range(22):
        polygons = plate(model.topological_snapshot(float(k)), pid)
        if not polygons:
            print('Plate absent at', k)
            break
        rotation = rot.get_rotation(float(k), pid, use_identity_for_missing_plate_ids=False)
        matrix = np.array([(rotation*pg.PointOnSphere(*v)).to_xyz() for v in np.eye(3)])
        pos = xyz@matrix
        points, flag = membership(polygons, pos)
        trench = [s.get_resolved_geometry() for p in polygons for s in p.get_boundary_sub_segments()
                  if s.get_feature().get_feature_type() == pg.FeatureType.gpml_subduction_zone]
        assert trench
        dist = np.array([R*min(pg.GeometryOnSphere.distance(x, line) for line in trench)
                         for x in points]).reshape(flag.shape)
        distance.append(dist)
        candidates = [s for p in polygons for s in p.get_boundary_sub_segments()]
        lines = [s.get_resolved_geometry() for s in candidates]
        types = np.array([str(s.get_feature().get_feature_type()) for s in candidates])
        nearest = np.array([np.argmin([pg.GeometryOnSphere.distance(x, line) for line in lines])
                            for x in points]).reshape(flag.shape)
        kinds.append(types[nearest])
        inside.append(flag)
        age.append(floor(k, pos))
        if not k:
            np.testing.assert_allclose(pos, xyz, atol=1.e-10)
            move.append(np.zeros_like(dist))
        else:
            move.append(2*R*np.arcsin(np.linalg.norm(pos-last, axis=-1)/2))
        last = pos
    inside, age, distance, move = map(np.array, [inside, age, distance, move])
    first = inside.argmax(0)
    def at(x, offset=0):
        return np.take_along_axis(x, (first[None]+offset).clip(max=len(x)-1), axis=0)[0]
    entered = inside.any(0) & (first > 0) & (first < len(inside)-1)
    valid = entered & at(inside, 1) & np.isfinite(at(age)) & np.isfinite(at(age, 1))
    close = at(distance) <= at(move)+46.
    keep = valid & close
    # Age at the older stage plus elapsed time predicts the younger stage's floor age.
    mismatch = np.abs(at(age, 1)+1-at(age))
    print(key, 'present control', ok.sum(), 'entered / dated / near / consistent',
          *[k.sum(0) for k in (entered, valid, keep, keep & (mismatch <= 1))])
    for i in range(3):
        print('p10,50,90 for first Ma, km inside, age, annual error',
              np.round([np.percentile(a[:, i][keep[:, i]], [10, 50, 90])
                        for a in (first, at(distance), at(age), mismatch)], 2))
    np.savez_compressed(OUT/f'{key}.npz', step=t['step'], age0=age0, entry=np.where(keep, at(age), np.nan),
                        kind=at(np.array(kinds)), loose=np.where(valid, at(age), np.nan),
                        first=first, mismatch=mismatch, distance=at(distance), move=at(move))


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    _, topo = reconstruction()
    model, _ = without_slabs(topo)
    for name in PLATE:
        sample(name, model)
