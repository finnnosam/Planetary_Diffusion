"""Check a donor trajectory against dated grids without carrying ages across plate changes."""
import numpy as np
import pygplates as pg
from run256 import OUT,PRIOR,read,save
from path250 import reconstruction,spin
from recover249 import DATA
from sample_ages import sample,read_grid
from compare234 import coords


def trial(rot,topo,site):
    t,pid = int(site['t']),int(site['donor'])
    lon,lat = np.radians([float(site[k]) for k in ('lon','lat')])
    x = np.array([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)])
    for k in range(t,251):
        if k>t:
            stage = rot.get_rotation(float(k),pid,float(k-1),use_identity_for_missing_plate_ids=False)
            if stage is None:
                break
            axis,angle = stage.get_euler_pole_and_angle()
            x = spin(x,np.array(axis.to_xyz()),angle)
        snapshot = pg.TopologicalSnapshot(topo,rot,float(k))
        a, = snapshot.get_point_locations([pg.PointOnSphere(*x)])
        rigid = a.located_in_resolved_boundary()
        plate = rigid or a.located_in_resolved_network()
        host = plate.get_feature().get_reconstruction_plate_id() if plate else -1
        u,v = coords(x[None])
        age, = sample(u,v,*read_grid(next(DATA.rglob(f'*AgeGrid-{k}.nc'))))
        if k==t:
            np.testing.assert_allclose(age,float(site['grid']),atol=1.e-5)
        good = bool(rigid and host==pid and np.isfinite(age) and age>=0.)
        yield dict(t=t,local=t+float(site['assigned']),stage=k,lon=u[0],lat=v[0],pid=host,
                   age=age,formed=k+age,accepted=good)
        if not good or age<1.:
            break


if __name__=='__main__':
    rot,topo = reconstruction()
    sites = [r for r in read(PRIOR/'sites.csv') if r['t'] in ('219','209','157')
             and r['kind']=='local' and float(r['offset'])==-.5]
    assert len(sites)==3
    save(OUT/'ages.csv',[r for site in sites for r in trial(rot,topo,site)])
