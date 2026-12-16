"""Export diagnostics for every original outlier, including missing trial paths."""
from pathlib import Path
import json

import numpy as np
from locations import OUT, END, sample, load, grid, distance, save
from events221 import first, neighbour


def series(x):
    return [round(float(v),2) if np.isfinite(v) else None for v in x]


def build():
    cells,xyz,tr,topo,use = sample()
    a = load('stages',OUT)
    loc = load('locations',OUT)
    ref = topo['xyz'][:END+1]
    gap = distance(ref,tr['pos'][:END+1])
    w = grid(180).area[cells]/1e6
    ids = np.flatnonzero(gap[-1]>250)
    ix = np.searchsorted(use,ids)
    nn = use[neighbour(xyz[use],gap[-1,use]>250)]
    tests = {}
    summary = []
    for name in ['guard','persist']:
        d = load(name+'-paths',OUT)
        v = distance(ref,d['pos'])
        tests[name] = v,d['stop'],d['reason']
        same = (d['key'][40]==tr['key'][40]) & np.isfinite(gap[-1]+v[-1])
        np.testing.assert_allclose(gap[-1,same],v[-1,same],atol=1e-8)
        for t in [40,150]:
            for label,z in [('control',gap[t]),(name,v[t])]:
                ok = np.isfinite(z)
                summary.append(dict(comparison=name,arm=label,age=t,sites=ok.sum(),coverage=100*w[ok].sum()/w.sum(),
                                    mean_km=np.average(z[ok],weights=w[ok]),far=(z>250).sum(),far_area=w[z>250].sum(),
                                    severe=(z>1000).sum(),severe_area=w[z>1000].sum()))
    save(OUT/'totals.csv',summary)
    common = []
    for t in range(END+1):
        values = dict(control=gap[t],**{k:v[0][t] for k,v in tests.items()})
        ok = np.isfinite(list(values.values())).all(0)
        for label,z in values.items():
            common.append(dict(age=t,arm=label,sites=ok.sum(),area=w[ok].sum(),
                               mean_km=np.average(z[ok],weights=w[ok]),far=(z[ok]>250).sum(),
                               severe=(z[ok]>1000).sum(),far_area=w[ok&(z>250)].sum()))
    save(OUT/'three-way.csv',common)
    rows,points = [],[]
    hit = first(a['defect']>5)
    for j in np.argsort(-gap[-1,ids]):
        k,r,c = ids[j],ix[j],nn[j]
        row = dict(site=k+1,lon=cells[k]%360-179.5,lat=89.5-cells[k]//360,control=gap[-1,k])
        curves = [series(gap[:,k])]
        for name,(v,stop,reason) in tests.items():
            row[name] = v[-1,k]
            row[name+'_stop'] = stop[k]
            row[name+'_reason'] = reason[k]
            curves.append(series(v[:,k]))
        rows.append(row)
        curves.append(series(gap[:,c]))
        points.append(dict(id=int(k+1),x=float(row['lon']),y=float(row['lat']),neighbour=int(c+1),curves=curves,
                           stops=[str(z[2][k]) for z in tests.values()],
                           hit=int(hit[r]),cross=int(np.argmax(gap[:,k]>250)),
                           err=series(a['defect'][:,r]),jump=series(a['jump'][:,r]),
                           net=series(a['network_error'][:,r]),pid=loc['pid'][:,r].tolist(),
                           kind=loc['kind'][:,r].tolist(),host=a['host'][:,r].tolist(),
                           target=a['target'][:,r].tolist(),hidden=tr['hidden'][:END+1,k].astype(int).tolist()))
    save(OUT/'outcomes.csv',rows)
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('/*SITES*/',json.dumps(points,separators=(',',':'))),encoding='utf8')


if __name__=='__main__':
    build()
