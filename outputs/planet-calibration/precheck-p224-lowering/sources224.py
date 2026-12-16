"""Attribute dry slab relief by load location and depth using the transpose of the same kernels."""
import numpy as np
from planet_tectonics.mantle_flow import point_alm, synthesis, alm_l, LAYER_M
from scripts.earth_event_atlas import coords, save
from record224 import OUT, ROOT, RUN, forced, NAMES
from process224 import read


def impact(flow,record,points,w):
    # Apply the degree-dependent radial response to the regional sampling weights
    # and evaluate this sensitivity at each load. No approximation by a centroid.
    l = flow.lmax
    test = point_alm(points,w/w.sum(),l)
    layer = ((record['z']-flow.z_cut)//LAYER_M).astype(int)
    impact = np.zeros(len(layer))
    kh = flow.kernels.KH[alm_l(l)]
    for k in np.unique(layer):
        j = layer==k
        stress = synthesis(test*kh[:,k],l,record['pos'][j])
        impact[j] = stress*record['mass'][j]*flow.factor[k]/flow.radii[k]**2/flow.rho_m
    expected = np.average(synthesis(record['H'],l,points),weights=w)
    np.testing.assert_allclose(impact.sum(),expected,atol=1e-5,rtol=0)
    return impact


def compare(sim,a,n,older,younger):
    g, flow = sim.g,sim.mantle.flow
    mask = a['region']==n
    w = a['area'][mask]
    times = [older,younger]
    nodes = [read(f'sample/{t:03}')['nodes'][mask] for t in times]
    points = [g.xyz[j] for j in nodes]
    contributions = []
    results = []
    for index,t in enumerate(times):
        rec = read(f'slabs/{t:03}')
        b,c = [impact(flow,rec,q,w) for q in points]
        actual = np.average(read(f'sample/{t:03}')['air'][mask],weights=w)
        np.testing.assert_allclose([b.sum(),c.sum()][index],actual,atol=1e-5,rtol=0)
        lon,lat = coords(rec['pos'])
        # Average both evaluation orders for an exact symmetric split.
        contributions.append(dict(lon=lon,lat=lat,depth=rec['z']/1e3,birth=-rec['born'],
                                  amount=[b,c][index]*(2*index-1),
                                  motion=(c-b)/2,change=(b+c)/2*(2*index-1),
                                  mass=rec['mass']*(2*index-1)/1e18))
    d = {k:np.concatenate([u[k] for u in contributions]) for k in contributions[0]}
    lon,lat = d['lon'],d['lat']
    # Load positions in the simulation's mantle frame, not trench identifications.
    for label,west,east,south,north in [('world',-180,180,-90,90),('Andes',-90,-55,-60,15),
                                      ('Indonesia',90,155,-15,15),('SW Pacific',155,180,-40,10),
                                      ('Australia and north',100,155,-45,10),('Peru',-85,-65,-20,0),
                                      ('central Andes',-75,-55,-40,-20),
                                      ('western Pacific',115,180,10,60)]:
        sel = (lon>=west)&(lon<east)&(lat>=south)&(lat<north)
        cuts = {'all':sel,'upper':sel&(d['depth']<660),'lower':sel&(d['depth']>=660),
                'young mean burial':sel&(d['birth']<older),'old mean burial':sel&(d['birth']>=older),
                'deep':sel&(d['depth']>=1000),'very deep':sel&(d['depth']>=1500)}
        if label=='world':
            cells = np.floor(lon/10)*100+np.floor(lat/10)
            for k in np.unique(cells):
                use = cells==k
                x,y = 10*int(np.floor(lon[use][0]/10)),10*int(np.floor(lat[use][0]/10))
                cuts[f'lon {x} lat {y}'] = use
        for part,m in cuts.items():
            row = dict(region=NAMES[n],older=older,younger=younger,box=label,part=part,
                       **{k:d[k][m].sum() for k in ['amount','motion','change','mass']})
            np.testing.assert_allclose(row['amount'],row['motion']+row['change'],atol=1e-7)
            results.append(row)
    return results


def main(events):
    sim,_ = forced.resume(ROOT,85,RUN)
    a = read('points')
    rows = []
    for n,older,younger in events:
        data = compare(sim,a,n,older,younger)
        rows.extend(data)
        print(NAMES[n],older,younger)
        for r in [r for r in data if r['part']=='all']+sorted([r for r in data if r['part'].startswith('lon')],key=lambda r:r['amount'])[:6]:
            print(r['box'],r['part'],*[round(r[k],1) for k in ('amount','motion','change','mass')])
    save(OUT/'sources.csv',rows)


if __name__=='__main__':
    from events224 import interesting, series
    main(interesting(*series()))
