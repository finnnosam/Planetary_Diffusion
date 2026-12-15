"""Six paired histories. All cohorts fixed by the original history and modern reference."""
import argparse
import csv
import json

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_atlas import save, endpoint
from scripts.earth_window_read import Regions
from scripts.earth_window_floor import local_metrics
from scripts.earth_windows import OUT,ROOT


def rows(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def slope(x,y,area):
    # Cell fixed effects. Age, mean reference height and its spatial
    # structure all cancel when centering the six alternatives at each site.
    dx = x-x.mean(0)
    dy = y-y.mean(0)
    return np.sum(area*dx*dy)/np.sum(area*dx**2)


def fields(names,t):
    a = []
    for name in names:
        with np.load(OUT/name/f'local-{t:03}.npz') as d:
            z = d['z'].astype(float)
            water = np.full(len(z),float(d['sea']))
            a.append(dict(z=z,bed=z+water,crust=d['thick'],sed=d['sed'],dyn=d['dyn'],water=water,
                          land=d['c'].astype(float),host=d['host']))
    return {k:np.stack([v[k] for v in a]).astype(float) for k in a[0]}


def coefficients(reg,modes):
    folders = {label:[f'infer-{label}-{i}' for i in range(1,7)] for label in modes}
    p = reg.paths
    initial = []
    for i in range(1,7):
        with np.load(OUT/f'inversions/initial-{i}.npz') as d:
            initial.append(d['field'][p['world'][250]])
    x = np.stack(initial)
    stats,summary,paired = [],[],[]
    for t in (250,240,210,200,199,190,130,90,51,40,30,20,10,0):
        cases = {}
        for arm,names in folders.items():
            f = fields(names,t)
            if t==250 and arm=='fade':
                T = f['crust']
            for name,m in reg.masks.items():
                q = m&(p['key'][250]>=0)
                a = reg.a[q]/reg.a[q].sum()
                for aspect,y in f.items():
                    if aspect=='host':
                        continue
                    for driver,basis in [('air',x),('inferred',T)]:
                        u,v = basis[:,q],y[:,q]
                        stats.append(dict(age=t,arm=arm,region=name,driver=driver,term=aspect,area=reg.a[q].sum(),
                                          within=slope(u,v,a),between=slope(u@a,v@a,1.),
                                          sd=np.std(v@a,ddof=1),mean=np.mean(v@a)))
            for i,label in enumerate(names):
                for region,q,row in local_metrics(reg,t,f['z'][i],fixed=True,patch=t in (0,199)):
                    a = reg.a[q]/row['area']
                    values = {k:a@f[k][i,q] for k in ('bed','crust','sed','dyn','water','land')}
                    row.setdefault('patch',np.nan)
                    summary.append(dict(age=t,arm=arm,draw=i+1,region=region,initial=x[i,q]@a,
                                         **values,**row))
                    cases[arm,i,region] = summary[-1]
        if 'parent' in modes:
            for i in range(6):
                for r in reg.masks:
                    a,b = cases['fade',i,r],cases['parent',i,r]
                    paired.append(dict(age=t,draw=i+1,region=r,**{k:b[k]-a[k] for k in
                                       ('z','bed','crust','sed','dyn','water','land','deficit','km3',
                                        'wet','below500','low','high','mae','patch')}))
    save(OUT/'inversions/effects.csv',stats)
    save(OUT/'inversions/locations.csv',summary)
    if paired:
        save(OUT/'inversions/parent.csv',paired)
    for r in ('Australia','Amazon','Parana','Europe'):
        for arm in modes:
            select = [v for v in stats if v['term']=='z' and v['driver']=='air'
                      and v['age'] in (250,210,0) and v['region']==r and v['arm']==arm]
            print(r,arm,[(int(x['age']),round(float(x['within']),3),round(float(x['between']),3),
                          round(float(x['mean'])),round(float(x['sd']))) for x in select],flush=True)


def summary(g,folders,report):
    """Record area and verification across families and matched ages."""
    out = OUT/report
    out.mkdir(exist_ok=True)
    frames = {'control':ROOT/'forced/000.npz','retained':ROOT/'keep-parent-207/000.npz'}
    records = []
    for case in folders:
        frames[case] = OUT/case/'000.npz'
        hist = [json.loads(v) for v in (OUT/case/'log.jsonl').read_text().splitlines()]
        if hist[-1]['t']!=0:
            raise ValueError(case)
        q = [r for r in hist if r['t']>-200 and 'mismatch_pct' in r]
        worst = max(q,key=lambda v:v['mismatch_pct'])
        records.append(dict(arm=case,mean=np.mean([v['mismatch_pct'] for v in q]),
                            maximum=worst['mismatch_pct'],when=-worst['t'],
                            peak=max(v['peak'] for v in hist),
                            crust=min(v['minimum'] for v in hist),
                            residual=max(abs(v['crust_delta_km3']) for v in q),
                            cover=max(abs(v['sediment_delta_km3']) for v in q),
                            water=max(abs(v['water']-1.335e9) for v in hist)))
    save(out/'controls.csv',records)
    endpoint(g,frames,out)


def futures(reg):
    tables,results = [],[]
    for t in (90,51):
        for mode in ('redraw','bridge'):
            for i in range(1,7):
                folder = OUT/f'{mode}-{t}-{i}'
                with np.load(folder/'000.npz') as data:
                    z = data['elevation_m'][reg.paths['modern']]
                    sea = float(data['sea'])
                data = json.loads((folder/'conditioning.json').read_text())
                for region,_,row in local_metrics(reg,0,z,patch=True):
                    results.append(dict(departure=t,arm=mode,draw=i,region=region,
                                        change=data['present_sd'],power=data['maximum_power'],sea=sea,**row))
                for x in rows(folder/'depth.csv'):
                    if int(x['age'])<=30:
                        tables.append(dict(departure=t,arm=mode,draw=i,**x))
    save(OUT/'futures.csv',results)
    save(OUT/'future-late.csv',tables)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['fade','parent','columns','future','maps'])
    a = p.parse_args()
    g = CubeSphere(217)
    reg = Regions(g)
    modes = [v for v in ('fade','parent','columns') if v in a.actions]
    names = [f'infer-{arm}-{i}' for arm in modes for i in range(1,7)]
    if modes:
        assert modes[0]=='fade'
        coefficients(reg,modes)
    if 'future' in a.actions:
        futures(reg)
        names.extend(f'{m}-{t}-{i}' for t in (90,51) for m in ('redraw','bridge') for i in range(1,7))
    if 'maps' in a.actions:
        summary(g,names,'draws')
