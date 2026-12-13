"""Build a 250 Ma slab record from earlier Müller 2022 mantle-frame data.

Requires the MantleOpt rotation file, Topologies and 250.nc through
500.nc every five Myr in data/Muller2022. No use of younger stages.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.mantle_flow import MantleFlow, SlabRecord, thermal_mass_excess
from planet_tectonics.params import PARAMS
from scripts.historical_start import reconstruction

FILES = DATA/'Muller2022'
PARCEL = ('pos', 'dirn', 'z', 'mass', 'born', 'speed')
R = 6371.


def sample(t, xyz):
    import h5py

    with h5py.File(FILES/f'{t}.nc') as f:
        if (not np.allclose(f['lat'][:], np.linspace(-90, 90, 1801))
                or not np.allclose(f['lon'][:], np.linspace(-180, 180, 3601))):
            raise ValueError('Unexpected age coordinates')
        lat = np.degrees(np.arcsin(xyz[..., 2].clip(-1, 1)))
        lon = np.degrees(np.arctan2(xyz[..., 1], xyz[..., 0]))
        return f['z'][:][np.rint(10*lat+900).astype(int), np.rint(10*lon+1800).astype(int)]


def frame(model, g, initial):
    import pygplates as pg

    current, _ = reconstruction()

    def correction(k):
        a, b = [q.get_rotation(250., k, use_identity_for_missing_plate_ids=False) for q in (current, model)]
        if a is None or b is None:
            raise ValueError(f'Missing tie plate {k}')
        return a*b.get_inverse()

    anchor = correction(701)
    rot = np.column_stack([(anchor*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])
    angles = {k: abs(np.degrees((correction(k)*anchor.get_inverse()).get_euler_pole_and_angle()[1]))
              for k in (101, 201, 301, 501, 601, 701, 801)}
    with np.load(initial) as d:
        ocean = np.isfinite(d['ages'])

    def diff(x):
        return 100*np.average(ocean != np.isfinite(sample(250, x)), weights=g.area)

    return rot, dict(angle_deg=abs(np.degrees(anchor.get_euler_pole_and_angle()[1])),
                     residual_deg=angles, raw_mask_pct=diff(g.xyz), rotated_mask_pct=diff(g.xyz@rot))


def trenches(model, features, t, rot):
    import pygplates as pg

    s = pg.TopologicalSnapshot(features, model, float(t))
    rows = s.calculate_plate_boundary_statistics(
        50/R, velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,
        earth_radius_in_kms=R, include_network_boundaries=True,
        boundary_section_filter=pg.FeatureType.gpml_subduction_zone)
    points = []
    for r in rows:
        sides = r.shared_sub_segment.get_overriding_and_subducting_plates(True)
        v = r.convergence_velocity_orthogonal
        if sides and sides[2] in ('Left', 'Right') and v is not None and np.isfinite(v):
            sign = 1 if sides[2] == 'Left' else -1
            points.append((r.boundary_point.to_xyz(), sign*np.array(r.boundary_normal.to_xyz()),
                           v, r.boundary_length*R))
    if not points:
        raise ValueError(f'No subduction at {t} Ma')
    pos, normal, conv, length = map(np.asarray, zip(*points))
    # Nearest age on the downgoing side along the great-circle normal.
    a = np.arange(50, 201, 50)[:, None, None]/R
    floor = sample(t, np.cos(a)*pos-np.sin(a)*normal)
    ages = floor[np.argmax(np.isfinite(floor), axis=0), np.arange(len(pos))]
    use = (conv > 0) & np.isfinite(ages)
    if not use.any() or (ages[use] < 0).any():
        raise ValueError(f'Invalid floor data at {t} Ma')
    stats = dict(t=t, total_km=sum(r.boundary_length*R for r in rows), resolved_km=length.sum(),
                 closing_km=length[conv > 0].sum(), used_km=length[use].sum(),
                 old_km=length[use & (ages > 250)].sum(), max_age=ages[use].max())
    speed = conv[use]*1e-3
    mass = thermal_mass_excess(ages[use], PARAMS['rho_mantle'], PARAMS['rho_water'])*speed*1e6*length[use]*1e3
    return (pos[use]@rot.T, normal[use]@rot.T, mass, speed), stats


def similarity(x, ref, area):
    w = area/area.sum()
    if x.ndim == 2:
        w = w[:, None]
    a, b = x-(x*w).sum(0), ref-(ref*w).sum(0)
    return dict(correlation=float((w*a*b).sum()/np.sqrt((w*a*a).sum()*(w*b*b).sum())),
                relative_rms=float(np.sqrt((w*(x-ref)**2).sum()/(w*ref**2).sum())))


def build(root):
    import pygplates as pg

    out = root/'prehistory'
    out.mkdir(exist_ok=False)
    model = pg.RotationModel(str(FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    features = [pg.FeatureCollection(str(p)) for p in sorted((FILES/'Topologies').glob('*.gpml'))]
    g = CubeSphere(217)
    rot, alignment = frame(model, g, root/'initial.npz')
    print(alignment, flush=True)
    if alignment['rotated_mask_pct'] >= alignment['raw_mask_pct'] or max(alignment['residual_deg'].values()) > 2:
        raise ValueError('Check reference frames before using this record')
    deposits, stages = {}, []
    for t in range(500, 250, -5):
        deposits[t], row = trenches(model, features, t, rot)
        stages.append(row)
        print(t, round(row['used_km']/row['closing_km'], 3), flush=True)
    flow = MantleFlow(g, dict(PARAMS, threads=2))
    cases = {}
    for span in (250, 200, 150, 100, 50, 25):
        r = flow.record = SlabRecord(PARAMS['slab_dip_deg'], PARAMS['lm_sink_mm_yr'])
        for t in range(250+span, 250, -1):
            r.advance(1., g.radius)
            # Hold the older observation for the following five one-Myr deposits.
            r.deposit(*deposits[((t+4)//5)*5], 1.-t)
            r.merge(g, flow.z_cut)
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1.e-11)
        flow.update()
        h, v = flow.h_air, flow.placed_velocity()
        if span == 250:
            ref_h, ref_v = h, v
            np.savez_compressed(out/'slabs.npz', **{k: getattr(r, k) for k in PARCEL},
                                deposited=r.deposited_kg, exited=r.exited_kg, n=217, t=-250,
                                dip=PARAMS['slab_dip_deg'], sink=PARAMS['lm_sink_mm_yr'], h_air=h)
        cases[span] = dict(retained_kg=r.total_mass(), deposited_kg=r.deposited_kg, exited_kg=r.exited_kg,
                           rms_m=np.sqrt(np.average(h*h, weights=g.area)), height=similarity(h, ref_h, g.area),
                           velocity=similarity(v, ref_v, g.area))
        print(span, cases[span], flush=True)
    data = dict(alignment=alignment, stages=stages, memory=cases)
    (out/'mantle.json').write_text(json.dumps(data, indent=2, allow_nan=False))


def inherit(mantle, path):
    """Use prior slabs immediately, retaining the independent mantle component."""
    flow = mantle.flow
    if flow is None or mantle.t0 != -250 or flow.record.size or mantle.unplaced is None:
        raise ValueError('Expected a fresh Earth Start mantle')
    r = flow.record
    with np.load(path) as data:
        if (data['t'] != mantle.t0 or data['n'] != mantle.g.n
                or data['dip'] != mantle.p['slab_dip_deg'] or data['sink'] != mantle.p['lm_sink_mm_yr']):
            raise ValueError('Incompatible slab history')
        for k in PARCEL:
            setattr(r, k, data[k])
        r.deposited_kg, r.exited_kg = float(data['deposited']), float(data['exited'])
        if r.born.max() > mantle.t0 or r.born.min() < -500 or not np.isfinite(r.mass).all() or (r.mass <= 0).any():
            raise ValueError('Invalid slab history')
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1.e-11)
        flow.update()
        np.testing.assert_allclose(flow.h_air, data['h_air'], atol=1e-6)
    # Only the handover clock moves. The random fields, knots and hotspots
    # keep their original epochs and random streams.
    mantle.t0 -= mantle.p['dt_knot_myr']


def omit_background(sim, *, initial_only=False):
    """Keep the slab share intact. Optionally omit only the starting random field."""
    m = sim.mantle
    if (sim.t != -250 or m is None or m.flow is None or not m.flow.record.size
            or m.unplaced is None or m.t0 + m.p['dt_knot_myr'] > sim.t):
        raise ValueError('Expected Earth Start with an active inherited slab field')
    if initial_only:
        if m.unplaced is None or np.count_nonzero(m.knots_t == sim.t) != 1:
            raise ValueError('Expected a starting background knot')
        # Leave every later draw and the interpolation clock untouched.
        i = int(np.flatnonzero(m.knots_t == sim.t)[0])
        m.unplaced[i] = np.zeros_like(m.unplaced[i])
    else:
        m.unplaced = None
    sim.dyn = m.topography(sim.t)
    sim.commit_surface()


def add_prior_flags(parser):
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument('--slabs', type=Path, help='Initial slab record from scripts.earth_mantle')
    choice.add_argument('--slabs-mean-start', type=Path, metavar='RECORD',
                        help='Use inherited slabs and omit only the 250 Ma random background draw. '
                             'Diagnostic with reduced power until the next draw.')
    choice.add_argument('--slabs-only', type=Path, metavar='RECORD',
                        help='Use inherited slabs with the random background omitted (reduced power diagnostic)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='Existing conditioned Earth Start run')
    build(parser.parse_args().root)
