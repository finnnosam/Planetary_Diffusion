"""Compare the supplied plate, direction and thermal mass to the nearest resolved arc."""
import numpy as np
from trace234 import mf, OUT, save, BASE
from compare234 import R, P, box, coords, ledger, trench, subsets, stats


def nearest(d,e,use_table_time):
    ref = np.full(len(d['age']),-1)
    times = d['burial']+((d['source']==1) if use_table_time else 0)
    for t in np.unique(times):
        i = np.flatnonzero(times==t)
        k = np.flatnonzero(e['burial']==t)
        if k.size:
            ref[i] = k[(d['pos'][i]@e['pos'][k].T).argmax(1)]
    assert (ref>=0).all()
    def distance(a,b):
        return R/1000*2*np.arcsin(np.minimum(1.,np.linalg.norm(a-b,axis=1)/2))
    p,q = d['pos'],e['pos'][ref]
    a,b = d['direction'],e['direction'][ref]
    # Transport the synthetic tangent along the short arc p to q.
    a = a-(np.sum(a*q,axis=1)/(1+np.sum(p*q,axis=1)))[:,None]*(p+q)
    return dict(km=distance(p,q),cross_km=distance(d['cross'],e['cross'][ref]),
                opposed=(a*b).sum(1)<0,angle=np.degrees(np.arccos(np.clip((a*b).sum(1),-1,1))),
                down_ref=e['donor'][ref],age_ref=e['age'][ref],speed_ref=e['speed'][ref],
                kg_ref=d['area']*mf.thermal_mass_excess(e['age'][ref],P['rho_mantle'],P['rho_water']))


def compare(name,d,e,rows):
    for tag,take in subsets(d).items():
        if tag not in ('pulse','late pulse','middle','late trench'):
            continue
        if name!='control' and tag=='middle' or name=='pair' and tag=='pulse':
            continue
        x = {k:v[take] for k,v in d.items()}
        for table_time in (False,True):
            r = nearest(x,e,table_time)
            for select,j in [('all',np.ones(len(r['km']),bool)),('near',r['km']<=150),
                             ('Izanagi',x['donor']==926),('Eurasia',x['donor']==301)]:
                if not j.any():
                    continue
                mass = x['mass'][j]
                def avg(a):
                    return np.average(a[j],weights=mass)
                row = stats(x,j)
                rows.append(dict(run=name,group=tag,table_time=table_time,sample=select,**row,
                                 km=avg(r['km']),cross_km=avg(r['cross_km']),
                                 direction_error_deg=avg(r['angle']),opposing=avg(r['opposed']),
                                 match_down=avg(x['donor']==r['down_ref']),
                                 age_ref=np.average(r['age_ref'][j],weights=x['area'][j]),
                                 matched_speed=avg(r['speed_ref'])*1000,matched_kg=r['kg_ref'][j].sum()))
            if tag=='pulse' and not table_time:
                save(OUT/f'{name}-pulse.csv',[dict(**{k:v[i] for k,v in x.items() if v.ndim==1},
                       **{k:v[i] for k,v in r.items()},lon=lon,lat=lat)
                       for i,(lon,lat) in enumerate(zip(*coords(x['pos'])))])


def surfaces():
    from maps230 import equirect_nodes, reduce_grid, terrain, marine_surface, grid
    from planet_grid.sphere_graph import CubeSphere
    import json
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    earth = grid(180)
    rows = []
    history = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    for name,start in [('pair',85),('early',100),('retain',100)]:
        for line in (OUT/name/f'replay-{start}.jsonl').read_text().splitlines():
            r = json.loads(line)
            t = r['age']
            ref = history[t]
            with np.load(OUT/name/f'surface-{t}.npz') as d:
                z = d['raw']
            with np.load(BASE/f'{t:03}.npz') as d:
                c = d['z'].astype(float)
            delta = z+r['sea']-c-ref['sea']
            region = box(g.xyz)
            for label,field in [('control',c),(name,z)]:
                v = reduce_grid(field[idx],4).ravel()
                raw,marine = [terrain(u.reshape(180,360)) for u in (v,marine_surface(v,earth)[0])]
                rows.append(dict(branch=name,age=t,run=label,ground_delta=np.average(delta[region],
                                 weights=g.area[region]) if label==name else 0,
                                 sea=(ref if label=='control' else r)['sea'],peak=field.max(),
                                 raw_m=raw['median_m'],marine_m=marine['median_m'],
                                 raw_pct=raw['land_pct'],marine_pct=marine['land_pct']))
    save(OUT/'terrain.csv',rows)


if __name__=='__main__':
    e = trench()
    rows = []
    for name,d in [('control',ledger()),('pair',ledger(OUT/'pair',85,70)),
                   ('early',ledger(OUT/'early',100,70)),('retain',ledger(OUT/'retain',100,70))]:
        compare(name,d,e,rows)
    save(OUT/'matched.csv',rows)
    surfaces()
