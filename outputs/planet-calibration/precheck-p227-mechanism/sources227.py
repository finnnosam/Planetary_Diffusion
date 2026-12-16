"""Exchange endpoint locations and fields, and integrate the stress of actual mantle parcels."""
import numpy as np
from replay227 import OUT, ROOT, RUN, forced
from causes227 import regions, load
from sources224 import impact
from scripts.earth_event_atlas import coords, save
from planet_tectonics.mantle_flow import synthesis, alm_l, Z_660_M


def parts(a,b,c,d):
    """Rows = older/younger field, columns = older/younger positions."""
    return ((b-a)+(d-c))/2, ((c-a)+(d-b))/2


def analyze(sim, a, x, region, mask, old, young, records):
    flow = sim.mantle.flow
    weights = a['area'][mask]
    pair = [old,young]
    points = [sim.g.xyz[x['nodes'][t,mask]] for t in pair]
    data, bands = [], []
    for i,t in enumerate(pair):
        rec = records[t]
        sign = 2*i-1
        h = [impact(flow,rec,q,weights) for q in points]
        np.testing.assert_allclose(h[i].sum(),np.average(x['air'][t,mask],weights=weights),
                                   atol=1e-5,rtol=0)
        lon,lat = coords(rec['pos'])
        data.append(dict(lon=lon,lat=lat,z=rec['z'],born=-rec['born'],mass=rec['mass']/1e18,
                         recent=np.full(len(lon),i==1),
                         motion=(h[1]-h[0])/2, field=(h[1]+h[0])*sign/2, net=h[i]*sign))
        degree = alm_l(flow.lmax)
        for lo,hi in [(1,3),(4,10),(11,flow.lmax)]:
            H = rec['H']*((degree>=lo)&(degree<=hi))
            bands.append([np.average(synthesis(H,flow.lmax,q),weights=weights) for q in points])
    d = {k:np.concatenate([v[k] for v in data]) for k in data[0]}
    rows = []
    def add(label,group,net,motion,field,m=None):
        np.testing.assert_allclose(net,motion+field,atol=1e-7)
        loads = [None,None] if m is None else [d['mass'][m&(d['recent']==v)].sum() for v in (False,True)]
        rows.append(dict(region=region,older=old,younger=young,source=label,group=group,
                         total_m=net,transport_m=motion,field_m=field,
                         start_mass_1e18kg=loads[0],end_mass_1e18kg=loads[1]))
    for k, label in enumerate(['1-3','4-10','11+']):
        vals = bands[k]+bands[k+3]
        add('degree',label,vals[3]-vals[0],*parts(*vals))
    np.testing.assert_allclose(sum(r['total_m'] for r in rows), d['net'].sum(),atol=1e-5)
    lon, lat = d['lon'], d['lat']
    for name,left,right,bottom,top in [('world',-180,180,-90,90),('Andes',-90,-55,-60,15),
            ('Peru',-85,-65,-20,0),('central Andes',-75,-55,-40,-20),
            ('120-140E 20-30S',120,140,-30,-20),
            ('Indonesia and New Guinea',90,155,-15,15),('SW Pacific',155,180,-40,10)]:
        keep = (lon>=left)&(lon<right)&(lat>=bottom)&(lat<top)
        groups = {'all':keep,'shallower than 660':keep&(d['z']<Z_660_M),
                  '660 to 1000':keep&(d['z']>=Z_660_M)&(d['z']<1e6),
                  '660 and deeper':keep&(d['z']>=Z_660_M),'1000 and deeper':keep&(d['z']>=1e6),
                  'mean burial predates window':keep&(d['born']>=old)}
        if name=='world':
            keys = np.floor(lon/10)*100+np.floor(lat/10)
            for key in np.unique(keys):
                m = keys==key
                groups[f'{int(lon[m][0]//10)*10}E {int(lat[m][0]//10)*10}N'] = m
        for group, m in groups.items():
            add(name,group,*(d[key][m].sum() for key in ['net','motion','field']),m=m)
    return rows


def main():
    a,x = load()
    sim,_ = forced.resume(ROOT,85,RUN)
    assert sim.mantle.flow.target_power is None
    records = {t:dict(np.load(OUT/f'load-{t:03}.npz')) for t in [40,25,30,15]}
    rows = []
    for name,m in regions(a).items():
        old,young = (40,25) if name in ('Amazon','Parana') else (30,15)
        result = analyze(sim,a,x,name,m,old,young,records)
        print(name,result[3],flush=True)
        rows.extend(result)
    north = [r for r in rows if r['region']=='North']
    south = [r for r in rows if r['region']=='South']
    for u,v in zip(north,south,strict=True):
        assert (u['source'],u['group']) == (v['source'],v['group'])
        diff = {k:u[k]-v[k] for k in ['total_m','transport_m','field_m']}
        rows.append(dict(u,region='North minus South',**diff))
    save(OUT/'source.csv',rows)


if __name__=='__main__':
    main()
