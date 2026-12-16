"""Frozen surface contrasts and attribution to individual mantle loads at the endpoints."""
import csv
import numpy as np
from sites229 import OUT, inputs, NAMES
from scan229 import save
from scripts.earth_event_atlas import coords
from sources224 import impact
from verify228 import resume


def sources(sim,x,k,w,o,y,meta):
    flow = sim.mantle.flow
    pts = [sim.g.xyz[x['nodes'][249-t,k]] for t in (o,y)]
    cols = []
    for i,t in enumerate((o,y)):
        with np.load(OUT/f'load-{t:03}.npz') as f:
            d = dict(f)
        h = [impact(flow,d,q,w) for q in pts]
        np.testing.assert_allclose(h[i].sum(),np.average(x['air'][249-t,k],weights=w),atol=1e-5,rtol=0)
        lon,lat = coords(d['pos'])
        sign = 2*i-1
        cols.append(dict(lon=lon,lat=lat,depth=d['z']/1e3,born=-d['born'],mass=sign*d['mass']/1e18,
                         motion=(h[1]-h[0])/2,field=sign*(h[0]+h[1])/2,net=sign*h[i]))
    p = {s:np.concatenate([r[s] for r in cols]) for s in cols[0]}
    lon,lat,z = p['lon'],p['lat'],p['depth']
    groups = {'global':z>=0,'upper':z<660,'lower':z>=660,'preexisting':p['born']>=o}
    tile = np.floor(lon/10)*100+np.floor(lat/10)
    for key in np.unique(tile):
        m = tile==key
        groups[f"{int(lon[m][0]//10)*10} E {int(lat[m][0]//10)*10} N"] = m
    for label,m in groups.items():
        row = dict(**meta,source=label,**{s:p[s][m].sum() for s in ('motion','field','net','mass')})
        np.testing.assert_allclose(row['net'],row['motion']+row['field'],atol=1e-6)
        yield row


def main():
    a,tracks,masks = inputs()
    tr = tracks['lagged']
    sim,_ = resume('lagged',85)
    with np.load(OUT/'terms.npz') as f:
        x = dict(f)
    np.testing.assert_array_equal(x['ages'],np.arange(249,75,-1))
    oldest_common = np.logical_and.reduce([v['key'][250]>=0 for v in tracks.values()])
    budgets,loads = [],[]
    with (OUT/'selected.csv').open() as f:
        requests = [(r['region'],int(r['older']),int(r['younger']),r['kind']) for r in csv.DictReader(f)
                    if r['arm']=='lagged' and r['kind'] in ('5 Myr','episode 25','1 Myr')]
    requests += [('North America',o,y,'phase') for o,y in
                 [(249,148),(148,138),(138,121),(116,76),(249,76)]]
    for name,o,y,kind in requests:
        if o>249 or y<x['ages'][-1]:
            continue
        k = masks[name]&(tr['key'][o]>=0)
        if kind in ('episode 25','phase'):
            k &= oldest_common
        w = a['area'][k]
        meta = dict(region=name,kind=kind,older=o,younger=y)
        row = dict(**meta,sites=int(k.sum()))
        for s,h in x.items():
            if s not in ('nodes','ages','cont'):
                row[s] = np.average(h[249-y,k]-h[249-o,k],weights=w)
        row['continental_pct'] = 100*np.average(x['cont'][249-y,k]&x['cont'][249-o,k],weights=w)
        np.testing.assert_allclose(row['ground'],sum(row[s] for s in ('base','thermal','air','swell','wet')),
                                   rtol=0,atol=1e-6)
        if (name in NAMES and kind=='5 Myr') or (kind=='episode 25' and name in ('North America','Australia')):
            loads.extend(sources(sim,x,k,w,o,y,meta))
        budgets.append(row)
    save(OUT/'budget.csv',budgets)
    save(OUT/'sources.csv',loads)


if __name__=='__main__':
    main()
