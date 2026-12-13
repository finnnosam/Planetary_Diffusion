"""Reference polygons and the same continental paths with the slab inputs removed."""
from collections import Counter
from pathlib import Path
import sys

import numpy as np
import pygplates as pg

from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from scripts.historical_start import reconstruction

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p186-arcs'))
from belts import ROOT, OUT as ARCS, R
from rocks import western

OUT = OUTPUTS/'earth-slabs-187'
EDGES = {101001: 'Laramide', 201117: 'Pampean', 201118: 'Payenia', 201119: 'Peruvian',
         201120: 'Puna', 201121: 'Altiplano', 201127: 'Colombian'}
SLAB = pg.FeatureType.create_gpml('TopologicalSlabBoundary')
EDGE = pg.FeatureType.create_gpml('SlabEdge')
OLDEST = 120


def references(f):
    for geom in f.get_all_topological_geometries():
        sections = geom.get_sections() if isinstance(geom, pg.GpmlTopologicalLine) else geom.get_boundary_sections()
        for section in sections:
            yield section.get_property_delegate().get_feature_id()
        if isinstance(geom, pg.GpmlTopologicalNetwork):
            for interior in geom.get_interiors():
                yield interior.get_feature_id()


def without_slabs(topo):
    # One unrelated Eurasian network section is also typed as SlabEdge.
    slab_refs = {dep for f in topo if f.get_feature_type() == SLAB for dep in references(f)}
    removed = {f.get_feature_id() for f in topo if f.get_feature_type() == SLAB or
               (f.get_feature_type() == EDGE and f.get_feature_id() in slab_refs)}
    kept = [f for f in topo if f.get_feature_id() not in removed]
    refs = {dep for f in kept for dep in references(f)}
    print('Dropped features, still referenced', len(removed), len(refs & removed))
    assert not refs & removed
    # Exclude standalone trench fragments belonging only to the reference.
    standalone = slab_refs - refs
    kept = [f for f in kept if f.get_feature_id() not in standalone]
    assert not any(f.get_reconstruction_plate_id() in EDGES for f in kept)
    by_id = {f.get_feature_id(): f for f in topo}
    shared = refs & slab_refs
    print('Shared sections', Counter(str(by_id[i].get_feature_type()) for i in shared))
    path, = (DATA/'Muller2019').glob('*v2.0*/*/SimplifiedFiles/*CombinedRotations.rot')
    poles = []
    dropped = set()
    for f in pg.FeatureCollection(str(path)):
        fixed, moving, _ = f.get_total_reconstruction_pole()
        if moving in EDGES:
            dropped.add(moving)
        else:
            assert fixed not in EDGES
            poles.append(f)
    assert dropped == EDGES.keys()
    return pg.TopologicalModel(kept, pg.RotationModel(poles), topological_snapshot_cache_size=12), shared


def regions():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as data:
        c, land = data['cont'], data['land']
    lat = np.degrees(np.arcsin(g.xyz[:, 2]))
    lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    us = western(lat, lon)
    sa = (lat >= -56) & (lat <= 14) & (lon >= -85) & (lon <= -50)
    ix = np.flatnonzero(c & (us | sa))
    return g, c, ix, us[ix], land[ix]


def reference(model, t, points):
    snap = model.topological_snapshot(float(t))
    for item in snap.get_resolved_topologies():
        f = item.get_feature()
        if f.get_feature_type() != SLAB:
            continue
        parts = [s.get_feature() for s in item.get_boundary_sub_segments()]
        # The leading edge sometimes uses a trench rotation. Southern is a composite.
        labels = {name for name in EDGES.values() for p in parts
                  if 'leading' in p.get_name().lower() and name.lower() in p.get_name().lower()}
        if f.get_name().startswith('Southern'):
            name = 'Southern'
        else:
            name, = labels
        poly = item.get_resolved_boundary()
        mask = np.array([poly.is_point_in_polygon(p) for p in points])
        print(t, f.get_name(), name, mask.sum(),
              round(poly.get_area()*R**2), 'km2', flush=True)
        yield name, mask, poly


def main(clean, past):
    OUT.mkdir(exist_ok=True)
    g, c, ix, us, land = regions()
    rot, topo = reconstruction()
    if clean:
        from trench import statistics
        model, shared = without_slabs(topo)
        records = []
    else:
        model = pg.TopologicalModel(topo, rot, topological_snapshot_cache_size=12)
        masks, stages, distances = {}, {}, {}
    points = [pg.PointOnSphere(*row) for row in g.xyz[ix]]
    xyz = [g.xyz[ix]]
    gaps = []
    for start in range(0, OLDEST, 10):
        span = model.reconstruct_geometry(points, float(start), oldest_time=float(start+10),
                                          youngest_time=float(start), deactivate_points=None)
        for t in range(0 if start == 0 else start+1, start+11):
            points = span.get_geometry_points(float(t), return_inactive_points=True)
            if t:
                xyz.append(np.array([p.to_xyz() for p in points]))
            loc = span.get_topology_point_locations(float(t), return_inactive_points=True)
            gaps.append([p.not_located_in_resolved_topology() for p in loc])
            if clean:
                records.append(statistics(model.topological_snapshot(float(t)), points, t, shared, past))
            else:
                for name, mask, polygon in reference(model, t, points):
                    if name not in masks:
                        masks[name] = np.zeros((OLDEST+1, len(ix)), bool)
                        stages[name] = np.zeros(OLDEST+1, bool)
                        distances[name] = np.full((OLDEST+1, len(ix)), np.nan)
                    assert not stages[name][t]
                    stages[name][t] = True
                    masks[name][t] = mask
                    # Only needed within episodes. A column older than t can leave
                    # the polygon at t, so its position is tested on this younger map.
                    distances[name][t] = [R*pg.GeometryOnSphere.distance(p, polygon) for p in points]
                if t == 3:
                    half = model.reconstruct_geometry(points, 3., oldest_time=3.5, youngest_time=3.,
                                                      time_increment=.5, deactivate_points=None)
                    mid, = [hit for label, hit, _ in reference(model, 3.5, half.get_geometry_points(3.5))
                            if label == 'Colombian']
        with np.load(ROOT/f'history-{start:03d}.npz') as old:
            np.testing.assert_array_equal(old['ix'], np.flatnonzero(c))
            d = np.linalg.norm(old['end'][np.searchsorted(old['ix'], ix)]-xyz[-1], axis=1)*R
        print(start+10, 'max km', d.max(), 'different > 1 m', (d > .001).sum(), flush=True)
        assert d.max() < .001
    if clean:
        fields = {key: np.array([row[key] for row in records]) for key in records[0]}
        np.savez_compressed(OUT/('past.npz' if past else 'motion.npz'), ix=ix, xyz=xyz, gaps=gaps, **fields)
    else:
        assert masks['Laramide'][:, us & land].any(0).sum() == 1227
        np.savez_compressed(OUT/'reference.npz', ix=ix, xyz=xyz, gaps=gaps, mid=mid,
                            **masks, **{'valid_'+k: v for k, v in stages.items()},
                            **{'edge_'+k: v for k, v in distances.items()})


if __name__ == '__main__':
    main('--clean' in sys.argv or '--past' in sys.argv, '--past' in sys.argv)
