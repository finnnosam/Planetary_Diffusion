"""Compare a reconstructed trench, rigid motions and projected velocity at the same stage."""
import numpy as np
from run258 import OUT,BEFORE,R,L,read,save
from motion258 import D,UNIT,mf
from match244 import select,data
from scripts.historical_start import reconstruction
import pygplates as pg


def check():
    site, = [r for r in read(BEFORE/'sites.csv') if r['lo']=='100' and r['clock']=='stage'
             and r['group']=='atlantic']
    t = int(float(site['t']))
    lon,lat = np.radians([float(site[k]) for k in ('lon','lat')])
    pos = np.array([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)])
    ref = data('earth')
    take = np.flatnonzero(select(ref,(902,101))&(ref['burial']==t))
    j = take[(ref['pos'][take]@pos).argmax()]
    p,h = ref['pos'][j],ref['direction'][j]
    np.testing.assert_allclose(ref['speed'][j]*1000,float(site['reference']))
    np.testing.assert_allclose(R/1000*np.arccos(p@pos),float(site['km']),atol=1.e-6)
    a = np.array([50.,100.,200.,500.])*1000/R
    d = np.r_[-a,a]
    q = np.cos(d[:,None])*p+np.sin(d[:,None])*h
    normal = np.cos(d[:,None])*h-np.sin(d[:,None])*p
    model,topo = reconstruction()
    snap = pg.TopologicalSnapshot(topo,model,float(t))
    points = [pg.PointOnSphere(*v) for v in q]
    vs = snap.get_point_velocities(points,velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,
                                   earth_radius_in_kms=R/1000)
    ids = []
    for v in snap.get_point_locations(points):
        region = v.located_in_resolved_boundary() or v.located_in_resolved_network()
        ids.append(region.get_feature().get_reconstruction_plate_id() if region else -1)
    velocity = np.array([v.to_xyz() if v else [np.nan]*3 for v in vs])
    values = dict(reconstruction=velocity)
    x,y = np.load(OUT/'vel.npy')[t]*UNIT
    for limit in (L,31):
        values[f'degree{limit}'] = (mf.gradient(x*(D<=limit),31,q)
                                    +np.cross(q,mf.gradient(y*(D<=limit),31,q)))
    rates = {}
    for name,field in values.items():
        v = (field*normal).sum(1)
        rates[name] = v[:4]-v[4:]
    for i,dist in enumerate(a):
        assert (ids[i],ids[i+4])==(902,101) and np.isfinite(rates['reconstruction'][i])
        yield dict(t=t,km=dist*R/1000,donor=ids[i],host=ids[i+4],mapped=ref['speed'][j]*1000,
                   **{name:v[i] for name,v in rates.items()})


if __name__=='__main__':
    save(OUT/'trench.csv',list(check()))
