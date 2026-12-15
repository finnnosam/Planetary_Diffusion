"""Compare cache units and sign against the original motion model."""
import numpy as np
import pygplates as pg

from planet_grid.sphere_graph import CubeSphere
from scripts.earth_windows import ROOT, OUT
from scripts.historical_start import reconstruction
from scripts.earth_event_atlas import save


def units():
    g = CubeSphere(217)
    model, features = reconstruction()
    rows = []
    for t in (85,51,40,30,20,10,1):
        with np.load(ROOT/'stages'/f'{t:03}.npz') as d:
            ids, raw, om = d['ids'], d['owner'], d['omega']
            n, v = d['network'],d['velocity']
        snapshot = pg.TopologicalSnapshot(features,model,float(t))
        rigid = np.flatnonzero(np.isin(raw,ids))[::173]
        wanted = np.cross(om[np.searchsorted(ids,raw[rigid])],g.xyz[rigid])*g.radius/1e3
        points = np.r_[rigid,n[::17]]
        data = snapshot.get_point_velocities([pg.PointOnSphere(*p) for p in g.xyz[points]],
            velocity_delta_time_type=pg.VelocityDeltaTimeType.t_to_t_minus_delta_t,earth_radius_in_kms=g.radius/1e3)
        vel = np.array([u.to_xyz() if u is not None else [np.nan]*3 for u in data])
        a = vel[:len(rigid)]
        np.testing.assert_allclose(vel[len(rigid):],v[::17],atol=1.e-8,rtol=1.e-7)
        m = np.linalg.norm(wanted,axis=1)>1.e-4
        ratio = np.linalg.norm(a[m],axis=1)/np.linalg.norm(wanted[m],axis=1)
        rel = np.linalg.norm(a[m]-wanted[m],axis=1)/np.linalg.norm(wanted[m],axis=1)
        row = dict(age=t, rigid=int(m.sum()), network=len(n[::17]), median_ratio=np.nanmedian(ratio),
                   median_error=np.nanmedian(rel), worst_error=np.nanmax(rel))
        rows.append(row)
        print(t,row,flush=True)
    save(OUT/'velocity.csv',rows)


if __name__=='__main__':
    units()
