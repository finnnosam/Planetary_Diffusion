"""Separate the named losses from changes in the site set, coastline and sea level."""
import csv
import json
import numpy as np

from fixed230 import OLD, OUT, save
from sites229 import HISTORY, masks, NAMES
from maps230 import CACHE, AGES, grid
from scan229 import reference, interval, winner, descents


def data():
    a = dict(np.load(OLD/'sites.npz'))
    tr = {name:dict(np.load(path/'lagged-tracks.npz')) for name,path in [('open',OLD),('partial',OUT)]}
    for v in tr.values():
        np.testing.assert_array_equal(a['site'],v['site'])
        np.testing.assert_array_equal(v['key']>=0,np.isfinite(v['ground']))
    return a,tr,masks(a),reference(a)


def read(arm):
    folder = (HISTORY if arm=='open' else OUT)/'lagged'
    with (folder/'history.jsonl').open() as f:
        rows = list(map(json.loads,f))
    assert [r['age'] for r in rows]==list(range(250,-1,-1))
    with (OUT/f'{arm}-late.csv').open() as f:
        late = list(csv.DictReader(f))
    for r in late:
        assert rows[250-int(r['age'])]['digest']==r['digest']
    assert len(late)==43
    return json.loads((folder/'params.json').read_text()),rows,late


def checks():
    results = []
    p0,baseline,_ = read('open')
    assert p0.pop('mantle_interface','open')=='open'
    for arm in ('open','partial'):
        p,h,late = read(arm)
        assert p.pop('mantle_interface','open')==arm
        assert p==p0
        for r,b in zip(h,baseline):
            if r['age']>=246:
                assert r['digest']==b['digest']
            if r['age']<240:
                for key in ('network_rule','parent_frame','crossing_rule','advect_domains','retired','created'):
                    assert r[key]==b[key],(key,r['age'])
        water = np.array([r['water'] for r in h])
        np.testing.assert_allclose(water,p['water_volume_km3'],rtol=1.e-7)
        peak = max(h,key=lambda r:r['peak'])
        pre = max(h[1:],key=lambda r:r['before_erosion']['peak_m'])
        rms = np.array([float(r['rms']) for r in late if int(r['age'])<=40])
        results.append(dict(arm=arm,steps=len(h),max_water_error=max(abs(water-p['water_volume_km3'])),
                            peak=peak['peak'],peak_age=peak['age'],peak_before=pre['before_erosion']['peak_m'],
                            pre_age=pre['age'],min_crust=min(r['minimum'] for r in h),sea=h[-1]['sea'],
                            rms_mean=rms.mean(),rms_max=rms.max(),rms_present=rms[-1],
                            matched_pct=100*sum(float(r['matched_step']) for r in late)/
                            sum(float(r['removed_step']) for r in late),
                            deposited_kg=late[-1]['supplied'],exited_kg=late[-1]['exited']))
    save(OUT/'checks.csv',results)


def events(a,tr,regions):
    w = a['area']
    keep = np.logical_and.reduce([v['key']>=0 for v in tr.values()])
    asks = set()
    with (OLD/'selected.csv').open() as f:
        for r in csv.DictReader(f):
            if r['arm']=='lagged' and r['kind'] in ('5 Myr','episode 25','1 Myr'):
                asks.add((r['region'],r['kind'],int(r['older']),int(r['younger'])))
    rows,summary,coverage = [],[],[]
    for name,k in regions.items():
        for o,y in [(250,0),(140,75),(125,115),(40,25),(30,0),(76,0)]:
            asks.add((name,'reference',o,y))
        for arm,v in tr.items():
            series = [interval(arm,v,name,k,w,t+5,t) for t in range(246)]
            worst = winner(series)
            summary.append(dict(worst,kind='5 Myr'))
            chosen = k&keep[250]
            h = np.average(v['ground'][:,chosen],weights=w[chosen],axis=1)
            broad = [interval(arm,v,name,chosen,w,o,y) for o,y in descents(h,25)]
            if broad:
                summary.append(dict(winner(broad),kind='episode 25',coverage=100*w[chosen].sum()/w[k].sum()))
            for t in AGES:
                cov = k&(v['key'][t]>=0)
                coverage.append(dict(region=name,arm=arm,age=t,sites=int(cov.sum()),
                                     paired=int((k&keep[t]).sum()),total=int(k.sum()),
                                     percent=100*w[cov].sum()/w[k].sum()))
    for name,kind,o,y in sorted(asks):
        k = regions[name]
        use = k&keep[250 if kind=='episode 25' else o]
        row = dict(region=name,kind=kind,older=o,younger=y,sites=int(use.sum()),coverage=100*w[use].sum()/w[k].sum())
        both = use.copy()
        for v in tr.values():
            both &= v['exact'][o]&v['exact'][y]
        row['exact_sites'] = int(both.sum())
        for arm,v in tr.items():
            d = interval(arm,v,name,use,w,o,y)
            for field in ('ground','median','sea','falling','start','end'):
                row[arm+'_'+field] = d[field]
            row[arm+'_exact'] = (np.average(v['ground'][y,both]-v['ground'][o,both],weights=w[both])
                                if both.any() else None)
        row['effect'] = row['partial_ground']-row['open_ground']
        rows.append(row)
    save(OUT/'intervals.csv',rows)
    save(OUT/'worst.csv',summary)
    save(OUT/'coverage.csv',coverage)


def heights(a,tr,regions,earth):
    w = a['area']
    area = grid(180).area
    rows,world = [],[]
    for t in AGES:
        with np.load(CACHE/f'{t:03}.npz') as d:
            z = d['z']
            display = d['earth_display'].ravel()
        valid = np.isfinite(earth[0,t//5])&(tr['open']['key'][t]>=0)&(tr['partial']['key'][t]>=0)
        for i,mode in enumerate(('raw','marine')):
            points = np.array([earth[i,t//5],tr['open'][mode][t],tr['partial'][mode][t]])
            if t==0:
                np.testing.assert_allclose(points,z[i][:,a['cells']],atol=.001)
            for name,k in regions.items():
                use = valid&k
                row = dict(region=name,age=t,mode=mode,sites=int(use.sum()))
                for label,h in zip(('Earth','open','partial'),points):
                    row[label] = np.average(h[use],weights=w[use])
                    row[label+'_mae'] = np.average(abs(h[use]-points[0,use]),weights=w[use])
                    row[label+'_wet'] = 100*np.average(h[use]<=0,weights=w[use])
                rows.append(row)
        for arm,h in zip(('open','partial'),z[0,1:]):
            earth_land,land = display>0,h>0
            world.append(dict(age=t,arm=arm,disagree_pct=100*np.average(earth_land!=land,weights=area),
                              intersection_union=area[earth_land&land].sum()/area[earth_land|land].sum(),
                              land_height_mae=np.average(abs(display[earth_land]-h[earth_land]),
                                                         weights=area[earth_land])))
    save(OUT/'heights.csv',rows)
    save(OUT/'registered.csv',world)


if __name__=='__main__':
    sample = data()
    events(*sample[:3])
    heights(*sample)
    checks()
