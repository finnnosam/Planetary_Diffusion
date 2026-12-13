"""Check modern flooding against ETOPO with consistent ice exclusions."""
import json
import h5py
import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from earth_trace import OUT, ROOT
from long import LONG, PAIR


def earth(g):
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
        z = d['elevation_m']
    lat = np.degrees(np.arcsin(g.xyz[:, 2]))
    lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    path, = (DATA/'Muller2019').glob('**/*Tectonics_v2.0_AgeGrid-0.nc')
    with h5py.File(path) as f:
        def index(axis, x):
            u = f[axis][:]
            return np.rint((x-u[0])/(u[1]-u[0])).astype(int)
        ages = f['z'][:][index('lat',lat),index('lon',lon)]
    mask = np.isnan(ages)
    assert 0.25 < mask.mean() < 0.5 and z.shape == mask.shape
    return z, mask, (lat > -30)&(lat < -20)&(lon > 120)&(lon < 145)


def compare(folder, region, z, c, a, valid, g):
    with np.load(folder/'000.npz') as d:
        h, cont = d['elevation_m'], d['continental']
    def interior(m):
        return m & (distance_to(~m, g.nbr, g.dist, 301e3) >= 300e3)
    earth_far, sim_far = interior(c), interior(cont)
    mask = earth_far & sim_far & valid
    def pct(m):
        return 100*a[valid & m].sum()/a[valid].sum()
    def rows(v, crust, far):
        out = dict(land=pct(v>0), continent=pct(crust))
        for key, m in dict(margin=crust & ~far, interior=far, common=mask, australia=region).items():
            out[key] = dict(area=pct(m), wet=pct(m & (v<=0)), deep=pct(m & (v < -500)),
                            wet_pct=100*np.average(v[m&valid] <= 0, weights=a[m&valid]),
                            mean_m=np.average(v[m&valid], weights=a[m&valid]))
        return out
    return dict(earth=rows(z,c,earth_far), sim=rows(h,cont,sim_far), box_common_pct=pct(mask&region)/pct(region)*100)


if __name__=='__main__':
    g = CubeSphere(217)
    z,c,box = earth(g)
    results = {}
    for name, folder in [('baseline', ROOT/'forced'), *((k,LONG/k) for k in PAIR)]:
        if not (folder/'000.npz').exists():
            continue
        r = results[name] = compare(folder, box, z, c, g.area, ~ice_mask(g), g)
        print(name, 'box common %', r['box_common_pct'])
        for k in ('earth','sim'):
            item = r[k]
            print(k, round(item['land'],2),round(item['continent'],2))
            for key in ('margin','interior','common','australia'):
                print(key,*[round(v,2) for v in item[key].values()])
    (OUT/'modern.json').write_text(json.dumps(results,indent=2,allow_nan=False))
