"""Matched comparisons against the saved pass 231 and 238 controls."""
from run240 import BASE, OUT, PREVIOUS, np
from audit240 import table
from compare237 import read, save
from compare238 import (trench, ledger, compare, CubeSphere, nearest_nodes, SITES, masks, kernels, fields,
                        metrics, compare_depth, terrain, marine_surface, grid, equirect_nodes, reduce_grid, timeline)
from compare235 import regions, nearest

ARMS = ('incoming','incoming-unique')


def balance(path,rows):
    def a(k):
        return np.array([r[k] for r in rows])
    observed = a('supplied')
    error = np.abs(observed-a('remaining')-a('exited'))/np.maximum(observed,1.)
    gap = a('missing_m2')/a('world_m2')
    coverage = np.abs(a('world_m2')-a('missing_m2')-a('exposed_m2'))/a('world_m2')
    assert max(error)<1.e-11 and max(coverage)<1.e-12
    assert max(abs(a('water')-1335e6))<.001
    assert a('copy').sum()==a('holes').sum()==0.
    for r in rows:
        assert r['supply']['matched_m2']<=r['supply']['removed_m2']+1.e-3
    return dict(run=path.name,steps=len(rows),peak=a('peak').max(),peak_age=a('age')[a('peak').argmax()],
                water=max(abs(a('water')-1335e6)),coverage_min=1.-max(gap),area_error=max(coverage),
                thermal=max(error),volume=a('volume')[-1],continent=a('continent')[-1],
                mass=a('supplied')[-1],covered=sum(r['supply'].get('covered',0) for r in rows))


def present(g,name,path,last,ground,gravity,surface):
    with np.load(BASE.parent/'lagged-tracks.npz') as f:
        good = f['key'][0]>=0
        nodes = nearest_nodes(g,f['pos'][0,good])
    with np.load(SITES/'sites.npz') as f:
        sites = dict(f)
    with np.load(path/'loads.npz') as f:
        k = kernels(tuple(f['radii']))[1]
        n,h,s,_ = fields(k,f['loads'])
    gravity.append(dict(run=name,**metrics(n,h.sum(0)),transition_km=compare_depth(s)[0]['cap_km']))
    with np.load(path/'surface-0.npz') as f, np.load(BASE/'000.npz') as base:
        raw = f['raw']
        level = raw[nodes]+last['sea']
        change = raw+last['sea']-base['z'].astype(float)-base['sea']
    v = reduce_grid(raw[equirect_nodes(g,720)],4).ravel()
    direct,marine = [terrain(a.reshape(180,360)) for a in (v,marine_surface(v,grid(180))[0])]
    surface.append(dict(run=path.name,age=0,median=direct['median_m'],land=direct['land_pct'],
                        marine_m=marine['median_m'],marine_land=marine['land_pct'],
                        delta_m=np.average(change,weights=g.area)))
    for region,j in masks(sites).items():
        ground.append(dict(run=name,region=region,height=np.average(level[j[good]],weights=sites['area'][j&good])))


def screen(name,d,e,lo,hi):
    # Split by actual entry source. Direction checks use the same reference
    # at entry as pass 235, including when the last free table was used.
    for region,j in regions(d['pos']).items():
        if region=='other':
            continue
        for source,take in [('visible',d['source']<5),('covered',d['source']>=5)]:
            keep = (d['burial']>=lo)&(d['burial']<=hi)&j&take
            if not keep.any():
                continue
            a = {k:v[keep] for k,v in d.items()}
            r = nearest(a,e,False)
            near = r['km']<=150
            def avg(k):
                return np.average(r[k],weights=a['mass'])
            yield dict(run=name,region=region,source=source,start=hi,n=len(a['mass']),
                       km2=a['area'].sum()/1e6,kg=a['mass'].sum(),wrong_pct=100*avg('opposed'),
                       angle=avg('angle'),distance=avg('km'),
                       near_pct=100*a['mass'][near].sum()/a['mass'].sum(),
                       near_wrong=100*np.average(r['opposed'][near],weights=a['mass'][near]) if near.any() else None)


def main():
    g,e = CubeSphere(217),trench()
    tables = {key:table(PREVIOUS,key) for key in ('late','trench','series','gravity','surface','ground')}
    checks,extra = [],[]
    for start,stop in ((42,0),(100,70),(250,0)):
        for arm in ARMS[:1 if start==250 else 2]:
            path = OUT/f'{arm}-{start}'
            name = arm if start!=250 else 'full'
            if not (path/f'replay-{start}.jsonl').exists():
                continue
            rows = read(path/f'replay-{start}.jsonl')
            if not rows or rows[-1]['age']!=stop:
                continue
            assert len(rows)==start-stop
            checks.append(balance(path,rows))
            if stop==0:
                present(g,name,path,rows[-1],tables['ground'],tables['gravity'],tables['surface'])
            for window,end,key,lo,hi in ((42,0,'late',8,32),(100,70,'trench',76,84)):
                if start not in (window,250):
                    continue
                d = ledger(path,start,end)
                if window==100 and start==250:
                    # Limit pulse to the same confirmation dates as the restart.
                    d = {k:v[d['confirmation']<100] for k,v in d.items()}
                tables[key].extend(compare(d,e,name,window==42))
                extra.extend(screen(name,d,e,lo,hi))
                if window==42:
                    timeline(tables['series'],name,d,g)
    for key,rows in tables.items():
        save(OUT/f'{key}.csv',rows)
    save(OUT/'checks.csv',checks)
    save(OUT/'source.csv',extra)


if __name__=='__main__':
    main()
