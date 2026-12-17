"""Compare the same crossing window and fixed surface trench windows on each replay."""
import json
import numpy as np
from contact235 import ARMS, OUT, OLD, BASE, save, coords, box, mf
from compare234 import ledger, trench, stats
from match234 import nearest
from maps230 import grid, terrain, reduce_grid, marine_surface, equirect_nodes
from planet_grid.sphere_graph import CubeSphere


def regions(p):
    lon,lat = coords(p)
    east = box(p)
    west = (lon>=-85)&(lon<-65)&(lat>=-45)&(lat<0)
    return {'East Asia':east,'Andes':west,'other':~east&~west,'global':np.ones(len(lon),bool)}


def compare(d,e,name,late=False):
    lo,hi = (8,32) if late else (76,84)
    entry = (d['burial']>=lo)&(d['burial']<=hi)
    masks = {k:j&entry for k,j in regions(d['pos']).items()}
    if not late:
        masks['pulse'] = d['pulse']
    for tag,j in masks.items():
        s = stats(d,j)
        if name=='E3':
            yield dict(run=name,region=tag,**s,wrong_pct=None,offset=None,entry_km=None,near_wrong=None)
            continue
        x = {k:v[j] for k,v in d.items()}
        r = nearest(x,e,False)
        def avg(v,take=slice(None)):
            return np.average(v[take],weights=x['mass'][take])
        yield dict(run=name,region=tag,**s,wrong_pct=100*avg(r['opposed']),offset=avg(r['cross_km']),
                   entry_km=avg(r['km']),near_wrong=100*avg(r['opposed'],r['km']<=150))


def main():
    e = trench()
    rows = list(compare(e,e,'E3'))
    for arm in ('control','early','retain',*ARMS):
        folder = OLD if arm=='control' else OLD/arm if arm in ('early','retain') else OUT/arm
        d = ledger(folder,100,70)
        rows.extend(compare(d,e,arm))
    save(OUT/'trench.csv',rows)
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    geo = grid(180)
    masks = regions(g.xyz)
    hist = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    peaks,results = [],[]
    for arm in ARMS:
        info = [json.loads(l) for l in (OUT/arm/'replay-100.jsonl').read_text().splitlines()]
        assert len(info)==30
        peaks.append(dict(run=arm,water=max(abs(r['water']-1335e6) for r in info),
                          mass=max(abs(r['supplied']-r['remaining']-r['exited'])/r['supplied'] for r in info),
                          peak=max(r['peak'] for r in info),**{k:sum(r[k] for r in info)
                          for k in ('held','flips','front','arcs','resolved')}))
        for r in info:
            t = r['age']
            if t%5:
                continue
            with np.load(OUT/arm/f'surface-{t}.npz') as f:
                z = f['raw']
            with np.load(BASE/f'{t:03}.npz') as f:
                c = f['z'].astype(float)
            delta = z+r['sea']-c-hist[t]['sea']
            for name,x in [(arm,z),('control',c)]:
                if name=='control' and arm!=ARMS[0]:
                    continue
                v = reduce_grid(x[idx],4).ravel()
                raw,marine = [terrain(u.reshape(180,360)) for u in (v,marine_surface(v,geo)[0])]
                results.append(dict(run=name,age=t,sea=(hist[t] if name=='control' else r)['sea'],
                    raw_m=raw['median_m'],marine_m=marine['median_m'],raw_pct=raw['land_pct'],
                    marine_pct=marine['land_pct'],**{k:np.average(delta[j],weights=g.area[j])
                    if name!='control' else 0 for k,j in masks.items()}))
    save(OUT/'checks.csv',peaks)
    save(OUT/'terrain.csv',results)


if __name__=='__main__':
    main()
