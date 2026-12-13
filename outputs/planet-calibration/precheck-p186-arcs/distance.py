"""Relax the arc filters on matched western sites. Check the clock's sensitivity to timing."""
import numpy as np

from planet_earth.crust1 import crust1_cell
from planet_grid.sphere_graph import CubeSphere
from belts import D, W, R, OUT, ROOT, reconstruction
from exposure import exact
from predict import REF
from replay import relocate
from score import matches


def main():
    import pygplates as pg
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as f:
        z, land = f['z'], f['land']
    with np.load(OUT/'dated-events.npz') as f:
        c, dates, region = f['c'], f['isotope'], f['region']
    active = dates.any(0) & (land & region)[c]
    donor = relocate(g, c, z, active)
    last = dates.argmax(0)
    different = active & (last != last[donor])
    with np.load(OUT/'isotope.npz') as a, np.load(OUT/'footprint.npz') as b:
        change = abs(a['thermal'][c]-b['thermal'][c])
    print('Sites, changed histories, changed latest step, both within 33 Myr, >1 km change',
          active.sum(), np.sum(active & (dates != dates[:, donor]).any(0)), different.sum(),
          np.sum(different & (last <= 33) & (last[donor] <= 33)), np.sum(active & (change > 1.)))
    print('Absolute change km', np.percentile(change[active], [25, 50, 75, 90, 100]))
    keep = exact()
    with np.load(REF/'moho-independent-n217.npz') as obs:
        h = obs['usgs_na']
        group = next(matches(g, dict(z=z, land=keep), obs, []))[1]
    high = group['cell'][(group['z'] > 2250) & (group['z'] <= 2750)]
    choose = (keep & np.isfinite(h) & np.isin(crust1_cell(g), high))[c]
    ix = np.flatnonzero(c)[choose]
    rot, topo = reconstruction()
    model = pg.TopologicalModel(topo, rot, topological_snapshot_cache_size=12)
    distances = []
    for start in range(0, 250, 10):
        if start:
            with np.load(ROOT/f'history-{start-10:03d}.npz') as f:
                xyz = f['end'][choose]
        else:
            xyz = g.xyz[ix]
        span = model.reconstruct_geometry([tuple(row) for row in xyz], float(start),
                                          oldest_time=float(start+10), youngest_time=float(start),
                                          deactivate_points=None)
        for t in range(start+1, start+11):
            points = span.get_geometry_points(float(t), return_inactive_points=True)
            pos = np.array([p.to_xyz() for p in points])
            stats = model.topological_snapshot(float(t)).calculate_plate_boundary_statistics(
                25/R, velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,
                earth_radius_in_kms=R, include_network_boundaries=True,
                boundary_section_filter=pg.FeatureType.gpml_subduction_zone)
            trench = np.array([row.boundary_point.to_xyz() for row in stats])
            distances.append(R*np.arccos(np.max(pos@trench.T, axis=1).clip(-1, 1)))
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            assert np.max(np.linalg.norm(f['end'][choose]-pos, axis=1))*R < .001
    km = np.array(distances)
    with np.load(OUT/'events.npz') as f:
        assert np.all(km[f['belt'][:, choose]] <= D+W+1e-4)
    print('Matched nodes', len(ix), 'cells ever within outer limit', len(np.unique(
        crust1_cell(g)[ix[km.min(0) <= D+W]])))
    for label, values in [('closest ever', km.min(0)), ('at date', km[dates[:, choose]]),
                          ('at latest date', km[last[choose], np.arange(len(ix))][active[choose]])]:
        print(label, 'n, beyond outer plus sampling, distance quartiles', len(values),
              np.sum(values > D+W+25), np.percentile(values, [25, 50, 75]))
    np.savez_compressed(OUT/'distances.npz', ix=ix, km=km, dates=dates[:, choose])


if __name__ == '__main__':
    main()
