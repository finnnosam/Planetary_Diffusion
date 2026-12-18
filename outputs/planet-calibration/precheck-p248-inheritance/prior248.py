"""Rebuild the old observations with source labels before any mantle transport."""
import json
import numpy as np
from scripts.earth_mantle import FILES, R, PARAMS, CubeSphere, frame, sample, thermal_mass_excess
from planet_grid.paths import OUTPUTS

OUT = OUTPUTS/'earth-inheritance-248'
OUT.mkdir(exist_ok=True)
OLD = OUTPUTS/'earth-history-173'


# Same observation procedure as scripts.earth_mantle.trenches, retaining both plate IDs.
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
                           v, r.boundary_length*R,
                           sides[1].get_feature().get_reconstruction_plate_id(),
                           sides[0].get_feature().get_reconstruction_plate_id()))
    if not points:
        raise ValueError(f'No subduction at {t} Ma')
    pos, normal, conv, length, donor, host = map(np.asarray, zip(*points))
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
    return dict(pos=pos[use]@rot.T,direction=normal[use]@rot.T,mass=mass,speed=speed,
                age=ages[use],area=speed*1e9*length[use],donor=donor[use],host=host[use]),stats



def main():
    import pygplates as pg
    model = pg.RotationModel(str(FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    features = [pg.FeatureCollection(str(p)) for p in sorted((FILES/'Topologies').glob('*.gpml'))]
    rot,alignment = frame(model,CubeSphere(217),OLD/'initial.npz')
    ref = json.loads((OLD/'prehistory/mantle.json').read_text())
    assert max(alignment['residual_deg'].values())<2.
    np.testing.assert_allclose(alignment['angle_deg'],ref['alignment']['angle_deg'])
    parts = []
    for row in ref['stages']:
        t = row['t']
        d,stats = trenches(model,features,t,rot)
        for k,v in stats.items():
            np.testing.assert_allclose(v,row[k],rtol=1.e-10)
        print(t,len(d['mass']),round(row['used_km']/row['closing_km'],3),flush=True)
        parts.append(dict(**d,stage=np.full(len(d['mass']),t)))
    a = {k:np.concatenate([d[k] for d in parts]) for k in parts[0]}
    assert len(parts)==50 and set(a['stage'])==set(range(255,501,5))
    with np.load(OLD/'prehistory/slabs.npz') as f:
        np.testing.assert_allclose(a['mass'].sum()*5,f['deposited'],rtol=1.e-10)
    np.savez(OUT/'prior.npz',**a)
    print('kg',a['mass'].sum()*5,'coverage',sum(r['used_km'] for r in ref['stages'])/
          sum(r['closing_km'] for r in ref['stages']))


if __name__=='__main__':
    main()
