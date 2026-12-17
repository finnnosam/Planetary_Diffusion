"""Compare coupled controls and reprice each positive deposit at its nominal area."""
import csv
import numpy as np
from run238 import OUT,PREV,BASE
from compare237 import read,CONTACT,save,compare,ledger,trench,CubeSphere,grid,terrain,reduce_grid,marine_surface,equirect_nodes
from late235 import nearest_nodes,SITES,masks,kernels,fields,metrics,compare_depth
from compare235 import regions


def existing(name):
    with (PREV/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def balance(p):
    rows = read(p)
    assert len(rows)==(25 if p.parent.name=='free' else 30 if '100.' in p.name else 42)
    def col(key):
        return np.array([r[key] for r in rows])
    coverage = 1-col('missing_m2')/col('world_m2')
    ledger_error = abs(col('world_m2')-col('missing_m2')-col('exposed_m2'))/col('world_m2')
    gap = col('world_m2')-col('nominal_m2')
    r = rows[-1]
    item = dict(run=p.stem if p.parent.name=='free' else p.parent.name,
                coverage_min=coverage.min(),coverage_mean=coverage.mean(),error=ledger_error.max(),
                missing_peak=col('missing_m2').max()/1.e6,initial_hidden=col('inherited_m2').sum()/1.e12,
                end_under=col('hidden_m2')[-1]/1.e12,nominal_gap=gap[-1]/1.e12,unread_max=col('unread').max(),
                double_max=col('larger_than_two').max(),repeated=col('repeated').sum(),
                water=max(abs(col('water')-1335.e6)),peak=max(col('peak')),floor=r['ocean_myr'],
                sea=r['sea'],ridge=col('ridge').sum()/1.e6,thermal=None)
    if 'supplied' in r:
        item['thermal'] = max(abs(col('supplied')-col('remaining')-col('exited'))/col('supplied'))
    return item


def andes(g):
    rows = []
    for name,folder in [('unique',CONTACT/'late'),('advected-unique',PREV/'advected-unique-42'),
                        ('footprint-unique',OUT/'footprint-unique-42')]:
        for r in read(folder/'replay-42.jsonl'):
            age = r['age']
            if not 8<=age<=32:
                continue
            with np.load(folder/f'loss-{age:03}.npz') as f:
                z = regions(g.xyz[f['removed_node']])['Andes']
                match = f['removed_match']
                nominal = g.area[f['removed_site']]/1e6
                for down,over in np.unique(np.stack([f['removed_down'][z],f['removed_over'][z]],1),axis=0):
                    j = z&(f['removed_down']==down)&(f['removed_over']==over)
                    rows.append(dict(run=name,age=age,grid=down,host=over,pid=r['ids'].get(str(down)),
                                     overriding=r['ids'].get(str(over)),lost=j.sum(),matched=(j&match).sum(),
                                     nominal_km2=nominal[j].sum(),matched_km2=nominal[j&match].sum()))
    save(OUT/'andes.csv',rows)


def main():
    g = CubeSphere(217)
    andes(g)
    checks = [balance(p) for p in sorted(OUT.glob('*/replay-*.jsonl'))]
    save(OUT/'checks.csv',checks)
    free = [balance(p) for p in sorted((OUT/'free').glob('*.jsonl'))]
    assert len(free)==7
    save(OUT/'free.csv',free)
    e = trench()
    cases = ('footprint','footprint-unique')
    price,series = [],[]
    for start,stop,file in ((100,70,'trench'),(42,0,'late')):
        rows = existing(file)
        if start==42:
            for name,folder in [('E3',None),('unique',CONTACT/'late'),('advected',PREV/'advected-42'),
                                ('advected-unique',PREV/'advected-unique-42')]:
                timeline(series,name,e if folder is None else ledger(folder,42,0),g)
        for name in cases:
            d = ledger(OUT/f'{name}-{start}',start,stop)
            if start==42:
                timeline(series,name,d,g)
            rows.extend(compare(d,e,name,start==42))
            nominal = g.area[d['site']]
            area = d['area']
            ratio = area/nominal
            lo,hi = (8,32) if start==42 else (76,84)
            by = {k:v&(d['burial']>=lo)&(d['burial']<=hi) for k,v in regions(d['pos']).items()}
            if start==100:
                by['pulse'] = d['pulse']
            for region,j in by.items():
                q = np.percentile(ratio[j],[10,50,90])
                price.append(dict(start=start,run=name,region=region,n=j.sum(),nominal=nominal[j].sum()/1.e12,
                                  actual=area[j].sum()/1.e12,nominal_kg=(d['mass'][j]/ratio[j]).sum(),
                                  actual_kg=d['mass'][j].sum(),p10=q[0],p50=q[1],p90=q[2]))
        save(OUT/f'{file}.csv',rows)
    save(OUT/'price.csv',price)
    save(OUT/'series.csv',series)
    with np.load(BASE.parent/'lagged-tracks.npz') as f:
        good = f['key'][0]>=0
        nodes = nearest_nodes(g,f['pos'][0,good])
    with np.load(SITES/'sites.npz') as f:
        sites = dict(f)
    ground,gravity = existing('ground'),existing('gravity')
    idx = equirect_nodes(g,720)
    geo = grid(180)
    surfaces = [r for r in existing('surface') if int(r['age'])==0]
    for name in cases:
        path = OUT/(name+'-42')
        r = read(path/'replay-42.jsonl')[-1]
        with np.load(path/'loads.npz') as f:
            k = kernels(tuple(f['radii']))[1]
            n,h,s,_ = fields(k,f['loads'])
        gravity.append(dict(run=name,**metrics(n,h.sum(0)),transition_km=compare_depth(s)[0]['cap_km']))
        with np.load(path/'surface-0.npz') as f, np.load(BASE/'000.npz') as base:
            raw = f['raw']
            level = raw[nodes]+r['sea']
            change = raw+r['sea']-base['z'].astype(float)-base['sea']
        v = reduce_grid(raw[idx],4).ravel()
        direct,marine = [terrain(a.reshape(180,360)) for a in (v,marine_surface(v,geo)[0])]
        surfaces.append(dict(run=name+'-42',age=0,median=direct['median_m'],land=direct['land_pct'],
                             marine_m=marine['median_m'],marine_land=marine['land_pct'],
                             delta_m=np.average(change,weights=g.area)))
        for region,j in masks(sites).items():
            ground.append(dict(run=name,region=region,
                               height=np.average(level[j[good]],weights=sites['area'][j&good])))
    save(OUT/'surface.csv',surfaces)
    save(OUT/'ground.csv',ground)
    save(OUT/'gravity.csv',gravity)


def timeline(rows,name,d,g):
    for region,mask in regions(d['pos']).items():
        for t in range(32,7,-1):
            j = mask&(d['burial']==t)
            rows.append(dict(run=name,region=region,age=t,km2=d['area'][j].sum()/1e6,
                             kg=d['mass'][j].sum(),n=j.sum(),
                             nominal=None if name=='E3' else g.area[d['site'][j]].sum()/1e6))


if __name__=='__main__':
    main()
