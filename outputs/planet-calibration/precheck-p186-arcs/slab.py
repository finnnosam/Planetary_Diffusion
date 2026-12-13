"""Independent geometry for a regional end-of-coverage heating bound, no use of rock dates in the event."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from belts import OUT, ROOT, reconstruction
from exposure import highlands, world
from replay import relocate
from rocks import western


def main():
    import pygplates as pg
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as data:
        c, land, z = data['cont'], data['land'], data['z']
    region = western(np.degrees(np.arcsin(g.xyz[:, 2])), np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0])))
    western_land = (region & land)[c]
    rot, topo = reconstruction()
    model = pg.TopologicalModel(topo, rot, topological_snapshot_cache_size=12)
    mask = np.zeros((250, c.sum()), bool)
    for start in range(40, 100, 10):
        with np.load(ROOT/f'history-{start-10:03d}.npz') as f:
            xyz = f['end'][western_land]
        span = model.reconstruct_geometry([tuple(row) for row in xyz], float(start),
                                          oldest_time=float(start+10), youngest_time=float(start),
                                          deactivate_points=None)
        for t in range(max(start+1, 49), start+11):
            slabs = [f for f in model.topological_snapshot(float(t)).get_resolved_topologies()
                     if f.get_feature().get_name().lower() == 'laramide flat slab']
            assert len(slabs) == 1
            polygon = slabs[0].get_resolved_boundary()
            points = span.get_geometry_points(float(t), return_inactive_points=True)
            mask[t-1, western_land] = [polygon.is_point_in_polygon(p) for p in points]
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            pos = np.array([p.to_xyz() for p in points])
            assert np.linalg.norm(pos-f['end'][western_land], axis=1).max()*6371 < .001
    hit = mask.any(0)
    last = mask.argmax(0)
    extra = np.zeros_like(mask)
    extra[last[hit], np.flatnonzero(hit)] = True
    perm = relocate(g, c, z, western_land)
    np.savez_compressed(OUT/'slab-events.npz', c=c, reset=extra, perm=perm, region=region)
    print('Sites, at 48 Ma, all western land', hit.sum(), extra[48].sum(), western_land.sum())
    with np.load(OUT/'dated-events.npz') as f:
        samples = f['isotope']
    after = hit & (samples & (np.arange(250)[:, None] < last)).any(0)
    print('Dated after last coverage', after.sum())
    highlands(g, z, dict(covered=world(c, hit), after=world(c, after),
                         moved=world(c, hit[perm])))


if __name__ == '__main__':
    main()
