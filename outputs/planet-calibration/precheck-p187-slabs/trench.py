"""Kinematics in the anchor frame. No segment names, IDs or slab polygons in the prediction."""
import numpy as np
from numba import njit
import pygplates as pg

from planet_tectonics.params import PARAMS

R = 6371.
D = PARAMS['subduction_d0_cont_km']
W = 2*PARAMS['subduction_sigma_cont_km']


@njit
def nearest(xyz, trench):
    ids = np.zeros(len(xyz), np.int64)
    for i, x in enumerate(xyz):
        best = 5.
        for j, y in enumerate(trench):
            d = (x[0]-y[0])**2 + (x[1]-y[1])**2 + (x[2]-y[2])**2
            if d < best:
                ids[i] = j
                best = d
    return ids


def statistics(snapshot, points, t, shared, past=False):
    dt = pg.VelocityDeltaTimeType
    rows = snapshot.calculate_plate_boundary_statistics(
        25/R, velocity_delta_time_type=dt.t_to_t_minus_delta_t if t and not past else dt.t_plus_delta_t_to_t,
        velocity_units=pg.VelocityUnits.kms_per_my, earth_radius_in_kms=R,
        include_network_boundaries=True, boundary_section_filter=pg.FeatureType.gpml_subduction_zone)
    trench, normals, upper, rates, ids = [], [], [], [], []
    for r in rows:
        sides = r.shared_sub_segment.get_overriding_and_subducting_plates(True)
        v = r.convergence_velocity_orthogonal
        if not sides or v is None or v <= PARAMS['boundary_min_mm_yr']:
            continue
        sign = 1 if sides[2] == 'Left' else -1
        trench.append(r.boundary_point.to_xyz())
        normals.append(sign*np.array(r.boundary_normal.to_xyz()))
        upper.append(sides[0].get_resolved_boundary())
        retreat = -sign*r.boundary_velocity_orthogonal
        down = r.right_plate_velocity if sign == 1 else r.left_plate_velocity
        incoming = sign*pg.Vector3D.dot(down, r.boundary_normal) + retreat
        rates.append((retreat, incoming))
        ids.append(r.boundary_feature.get_feature_id())
    assert len(trench) and np.isfinite(rates).all()
    xyz = np.array([p.to_xyz() for p in points])
    trench, normals = np.array(trench), np.array(normals)
    j = nearest(xyz, trench)
    d = 2*R*np.arcsin(np.linalg.norm(xyz-trench[j], axis=1)/2)
    side = (xyz*normals[j]).sum(1) > 0
    arc = side & (d >= D-W) & (d <= D+W)
    belt = arc.copy()
    belt[arc] = [upper[j[i]].is_point_in_polygon(points[i]) for i in np.flatnonzero(arc)]
    retreat, incoming = np.array(rates)[j].T
    # Audit labels are never used for the predictor.
    return dict(distance=d, side=side, arc=arc, belt=belt, retreat=retreat, incoming=incoming,
                normal=normals[j], shared=np.array([i in shared for i in ids])[j],
                section=np.array([i.get_string() for i in ids], dtype='S60')[j])


def predict(distance, side, normal, retreat, incoming, horizon=12, past=True):
    """Rows count Ma before present. Use the velocity for k to k-1 at the specified end."""
    reach = np.zeros_like(distance, dtype=float)
    for t in range(len(reach)-horizon):
        length = np.zeros(reach.shape[1])
        for k in range(t+horizon, t, -1):
            i = k-1 if past else k
            length = np.maximum(0., length + np.minimum(retreat[i], incoming[i]))
            consistent = side[k] & side[k-1] & ((normal[k]*normal[k-1]).sum(1) > 0)
            length[~consistent] = 0.
        reach[t] = length
    covered = (reach > 0) & side & (distance >= D-W) & (distance <= D+reach)
    return covered, reach
