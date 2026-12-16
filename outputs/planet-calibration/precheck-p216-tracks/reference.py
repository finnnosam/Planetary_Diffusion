"""Modern 1-degree land centres in two published reconstruction models."""
import numpy as np
import pygplates as pg

from collect import OUT
from scripts.earth_frame import _rotation, atlas_path, reference_rotation
from scripts.earth_history import read_earth
from scripts.historical_start import reconstruction

AGES = np.arange(0, 251, 5)


def seeds():
    cells = np.flatnonzero(read_earth(0).ravel() > 0)
    lon = np.radians(cells%360-179.5)
    lat = np.radians(89.5-cells//360)
    return cells, np.column_stack((np.cos(lon)*np.cos(lat), np.sin(lon)*np.cos(lat), np.sin(lat)))


def topology():
    cells, xyz = seeds()
    model, topo = reconstruction()
    engine = pg.TopologicalModel(topo, model, topological_snapshot_cache_size=2)
    path = engine.reconstruct_geometry(pg.MultiPointOnSphere(xyz.tolist()), initial_time=0,
                                       oldest_time=250, youngest_time=0, time_increment=1)
    print('topology complete')
    pos = np.full((251, *xyz.shape), np.nan)
    deform = np.zeros(pos.shape[:2], bool)
    valid = np.ones(len(cells), bool)
    for t in range(251):
        pts = path.get_geometry_points(t, return_inactive_points=True)
        loc = path.get_topology_point_locations(t, return_inactive_points=True)
        if pts is None:
            break
        for j in np.flatnonzero(valid):
            if pts[j] is None or loc[j] is None or loc[j].not_located_in_resolved_topology():
                valid[j] = False
                continue
            deform[t,j] = loc[j].located_in_resolved_network_deforming_region() is not None
            pos[t,j] = pts[j].to_xyz()
        if t % 25 == 0:
            print(t, 'active', valid.sum())
    np.savez_compressed(OUT/'topology.npz', cells=cells, xyz=pos, deform=deform)


def atlas():
    cells, xyz = seeds()
    model, _ = reconstruction()
    base = atlas_path('smooth')
    paleo = pg.RotationModel(str(base/'PALEOMAP_PlateModel.rot'))
    poly = pg.PlatePartitioner(pg.FeatureCollection(str(base/'PALEOMAP_PlatePolygons.gpml')), paleo, 0.)
    ids = np.full(len(cells), -1)
    for j,p in enumerate(xyz):
        part = poly.partition_point(pg.PointOnSphere(*p))
        if part is not None:
            ids[j] = part.get_feature().get_reconstruction_plate_id()
    pos = np.full((len(AGES), *xyz.shape), np.nan)
    pos[0] = xyz
    frame = []
    for i,age in enumerate(AGES):
        frame.append(reference_rotation(model, paleo, int(age)))
        for k in np.unique(ids[ids >= 0]):
            r = _rotation(paleo, int(k), int(age))
            if r is None:
                ids[ids == k] = -1
            else:
                pos[i, ids == k] = xyz[ids == k]@r.T
        if age % 50 == 0:
            print(age, 'atlas', (ids >= 0).sum())
    np.testing.assert_allclose(pos[0], xyz, atol=1e-10)
    np.savez_compressed(OUT/'atlas.npz', cells=cells, xyz=pos, frame=frame)


if __name__ == '__main__':
    atlas()
    topology()
