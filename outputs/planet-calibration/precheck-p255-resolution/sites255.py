"""Sample both sides of the trench on the dated 2019 grid and resolved topology."""
import numpy as np
import pygplates as pg
from run255 import OUT, save, read
from path250 import load, reconstruction
from match244 import data
from recover249 import DATA
from sample_ages import sample,read_grid
from compare234 import coords


def inspect(d,ref,rot,topo,site):
    t = int(float(site['t']))
    pair = int(site['down']),int(site['over'])
    grid = read_grid(next(DATA.rglob(f'*AgeGrid-{t}.nc')))
    snapshot = pg.TopologicalSnapshot(topo,rot,float(t))
    offsets = np.array([-1.5,-1.,-.5,0.,.5,1.,1.5])
    a = np.radians(offsets[:,None])
    for kind,h in [('local',d),('mapped',ref)]:
        i = int(site['local_index' if kind=='local' else 'ref_index'])
        assert h['burial'][i]==t and (h['donor'][i],h['host'][i])==pair
        assert h['age'][i]==float(site['floor' if kind=='local' else 'ref_floor'])
        q = np.cos(a)*h['pos'][i]+np.sin(a)*h['direction'][i]
        x,y = coords(q)
        values = sample(x,y,*grid)
        places = snapshot.get_point_locations([pg.PointOnSphere(*v) for v in q])
        if kind=='mapped':
            finite = values[:3][::-1]
            np.testing.assert_allclose(finite[np.isfinite(finite)][0],float(site['ref_floor']),atol=1.e-5)
        for n,place in enumerate(places):
            plate = place.located_in_resolved_boundary() or place.located_in_resolved_network()
            pid = plate.get_feature().get_reconstruction_plate_id() if plate else -1
            yield dict(t=t,donor=pair[0],host=pair[1],kind=kind,offset=offsets[n],lon=x[n],
                       lat=y[n],pid=pid,grid=values[n],assigned=h['age'][i])


if __name__=='__main__':
    rot,topo = reconstruction()
    d,ref = load('local'),data('earth')
    rows = []
    for site in read(OUT/'matches.csv'):
        if site['down']=='926' and float(site['share'])>.12:
            rows.extend(inspect(d,ref,rot,topo,site))
    save(OUT/'sites.csv',rows)
