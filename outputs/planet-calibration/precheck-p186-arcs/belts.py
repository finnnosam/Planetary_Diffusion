"""Reconstruct pass 185 trajectories and measure continental arc exposure in material coordinates."""
from pathlib import Path
import sys
import time

import numpy as np
from numba import njit

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import PARAMS
from scripts.historical_start import reconstruction

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p185-history'))
from track_columns import ROOT

OUT = OUTPUTS/'earth-arcs-186'
R = 6371.
D = PARAMS['subduction_d0_cont_km']
W = 2*PARAMS['subduction_sigma_cont_km']


@njit
def near(xyz, trench, chord):
    """Nearest sample within the outer radius. Adjacent Cartesian bins cover the chord ball."""
    n = int(2/chord)+1
    heads = np.full((n, n, n), -1)
    prev = np.empty(len(trench), np.int64)
    for j in range(len(trench)):
        a, b, c = np.floor((trench[j]+1)/chord).astype(np.int64)
        prev[j] = heads[a, b, c]
        heads[a, b, c] = j
    ids = np.full(len(xyz), -1)
    for i in range(len(xyz)):
        u, v, w = np.floor((xyz[i]+1)/chord).astype(np.int64)
        best = chord**2
        for a in range(max(0, u-1), min(n, u+2)):
            for b in range(max(0, v-1), min(n, v+2)):
                for c in range(max(0, w-1), min(n, w+2)):
                    j = heads[a, b, c]
                    while j >= 0:
                        d = ((trench[j, 0]-xyz[i, 0])**2+(trench[j, 1]-xyz[i, 1])**2+
                             (trench[j, 2]-xyz[i, 2])**2)
                        if d <= best:
                            best = d
                            ids[i] = j
                        j = prev[j]
    return ids


def exposure(snapshot, points, check=False):
    import pygplates as pg
    rows = snapshot.calculate_plate_boundary_statistics(
        25/R, velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,
        velocity_units=pg.VelocityUnits.kms_per_my, earth_radius_in_kms=R,
        include_network_boundaries=True, boundary_section_filter=pg.FeatureType.gpml_subduction_zone)
    sample, normal, upper = [], [], []
    for r in rows:
        sides = r.shared_sub_segment.get_overriding_and_subducting_plates(True)
        v = r.convergence_velocity_orthogonal
        if sides and v is not None and v > PARAMS['boundary_min_mm_yr']:
            sample.append(r.boundary_point.to_xyz())
            normal.append(np.array(r.boundary_normal.to_xyz())*(1 if sides[2] == 'Left' else -1))
            upper.append(sides[0])
    trench, normals = np.array(sample), np.array(normal)
    assert len(sample)
    xyz = np.array([p.to_xyz() for p in points])
    chord = 2*np.sin((D+W)/(2*R))
    ids = near(xyz, trench, chord)
    if check:
        for i in np.linspace(0, len(points)-1, 200).astype(int):
            distances = np.linalg.norm(xyz[i]-trench, axis=1)
            assert (ids[i] >= 0) == (distances.min() <= chord)
            if ids[i] >= 0:
                assert distances[ids[i]] <= distances.min()+1e-12
        # Validate which side the normal enters, independent of the polarity sign code.
        def fraction(sign):
            test = np.cos(5/R)*trench+sign*np.sin(5/R)*normals
            return np.mean([p.get_resolved_boundary().is_point_in_polygon(pg.PointOnSphere(*x))
                            for p, x in zip(upper, test)])
        positive, negative = fraction(1), fraction(-1)
        print('Upper polygon occupancy at +/-5 km', positive, negative, flush=True)
        assert positive > .9 and negative < .1
    x = np.flatnonzero(ids >= 0)
    j = ids[x]
    d = 2*R*np.arcsin(np.linalg.norm(xyz[x]-trench[j], axis=1)/2)
    side = np.sum(xyz[x]*normals[j], axis=1) > 0.
    candidates = x[(d >= D-W) & side]
    belt = np.zeros(len(points), bool)
    belt[candidates] = [upper[ids[i]].get_resolved_boundary().is_point_in_polygon(points[i]) for i in candidates]
    return belt, len(candidates), len(trench)


def main():
    import pygplates as pg
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    rot, topo = reconstruction()
    model = pg.TopologicalModel(topo, rot, topological_snapshot_cache_size=12)
    for start in range(0, 250, 10):
        path = OUT/f'belt-{start:03d}.npz'
        if path.exists():
            continue
        before = time.monotonic()
        with np.load(ROOT/f'history-{start:03d}.npz') as old:
            ix, end = old['ix'], old['end']
        if start:
            with np.load(ROOT/f'history-{start-10:03d}.npz') as old:
                xyz = old['end']
        else:
            xyz = g.xyz[ix]
        span = model.reconstruct_geometry([tuple(row) for row in xyz], float(start),
                                          oldest_time=float(start+10), youngest_time=float(start),
                                          deactivate_points=None)
        belts, stats = [], []
        for t in range(start+1, start+11):
            points = span.get_geometry_points(float(t), return_inactive_points=True)
            mask, n, length = exposure(model.topological_snapshot(float(t)), points, t in (1, 100, 250))
            belts.append(mask)
            stats.append([mask.sum(), n, length])
        delta = np.linalg.norm(end-np.array([p.to_xyz() for p in points]), axis=1)*R
        print(start+10, 'Myr, seconds', round(time.monotonic()-before, 1), 'max delta km', delta.max(),
              'nodes over window', np.any(belts, axis=0).sum(), flush=True)
        assert delta.max() < .001
        tmp = path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp, ix=ix, belt=belts, stats=stats, delta_km=delta.max())
        tmp.replace(path)


if __name__ == '__main__':
    main()
