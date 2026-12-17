"""Check paired snapshots, real losses, the 42 Ma cohorts, and matched Earth histories."""
from collections import Counter
from unittest.mock import patch
import sys

import numpy as np

from control242 import OUT, PREV, FULL, save, records
import earth241
from audit240 import CASES, table, positive, removed
from compare240 import balance, present, CubeSphere, regions
from compare234 import coords
from flux241 import decorate, ledger, stats, trench
from age235 import sample


def contacts(g, early, north, late, extra=()):
    rows, edges, ages = [], [], []
    reference = [r for r in table(PREV,'earth-contacts') if r['arm']=='full']
    for t,arm in [(231,early),(230,early),(228,early),(63,north),(29,late)]:
        cases = [r for r in reference if int(r['t'])==t]
        nodes = np.array([int(r['node']) for r in cases])
        near = (g.xyz@g.xyz[nodes].T).max(1)>np.cos(150e3/g.radius)
        for label in ('control',arm,*extra):
            name = ('tri232' if t>=228 else f'tri{t+1}') if label=='junction' else label
            folder = OUT/name
            with np.load(folder/f'g{t}.npz') as file:
                f = dict(file)
            m = dict(f['ids'])
            for r,w in zip(cases,nodes):
                rows.append(dict(**r,run=name,material=m[f['material'][w]],motion=m[f['owner'][w]],
                                 under=f['trench'][w],model_age=f['age'][w],opening=f['new_crust'][w]))
            if t>=228:
                ref = sample(np.full(g.size,t),*coords(g.xyz))
                valid = np.isfinite(ref)&~f['cont']
                for region,j in [('local',valid&((g.xyz@g.xyz[nodes].T).max(1)>np.cos(500e3/g.radius))),
                                 ('global',valid)]:
                    ages.append(dict(t=t,run=name,region=region,area=g.area[j].sum()/1e6,
                                     gaps=f['new_crust'][j].sum(),mae=np.average(abs(f['age'][j]-ref[j]),
                                                                               weights=g.area[j])))
            else:
                for a in range(t+2,t-4,-1):
                    if label=='junction' and a>t:
                        continue
                    with np.load(folder/f'g{a}.npz') as x:
                        ids = dict(x['ids'])
                        j = near & x['trench'] & (x['conv_rate']>0)
                        counts = Counter((ids[u],ids[v]) for u,v in zip(x['owner'][j],x['b_other'][j]))
                        for (down,over),n in counts.items():
                            edges.append(dict(run=name,window=t,t=a,down=down,over=over,n=n))
    for name,data in [('contacts',rows),('edges',edges),('ages',ages)]:
        save(OUT/f'{name}.csv',data)


def cohorts(g,folder):
    good = {int(r['site']) for r in table(CASES,'results') if r['same']=='1' and float(r['represented'])>0}
    cohort = table(CASES,'lineage')
    expected = {(5,int(r['site']),float(r['born'])):int(r['u']) for r in cohort
                if r['grid']=='5' and int(r['site']) in good}
    absent = {(59,int(r['site']),float(r['born'])) for r in cohort if r['grid']=='59' and r['origin']!='restart'}
    assert len(expected)==478 and len(absent)==660
    hits,missing = [],[]
    for age in range(41,-1,-1):
        with np.load(folder/f'loss-{age:03}.npz') as f:
            new,y = removed(f),positive(f)
            assert all(f['removed_match'][new[a]] for a in y)
            if 8<=age<=32:
                missing.extend(k for k in absent&new.keys() if f['removed_over'][new[k]]==42 and
                               regions(g.xyz[[f['removed_node'][new[k]]]])['Andes'][0])
            for k in sorted(expected.keys()&new.keys()):
                hits.append(dict(site=k[1],expected=expected[k],age=age,over=f['removed_over'][new[k]],
                                 km2=f['area'][y[k]]/1e6 if k in y else 0))
    save(folder/'verified.csv',hits)
    print('478 cohort', len(hits), sum(r['km2']>0 for r in hits),sum(r['expected']==r['age'] for r in hits),
          sum(r['km2'] for r in hits),'copies',len(missing))


def effects(g, arms):
    e = trench()
    runs, flux, ground, gravity, surface, tracks = [],[],[],[],[],[]
    pairs, windows = [],[]
    for name in arms:
        path = FULL if name=='control' else OUT/name
        start = 250 if name in ('control','history','continuous') else 42
        log = records(path,[start])
        runs.append(balance(path,[log[t] for t in range(start-1,-1,-1)]))
        present(g,name,path,log[0],ground,gravity,surface)
        d = decorate(ledger(path,start,0),e)
        for region in ('East Asia','global','Andes'):
            j = d[region]&(d['burial']>=8)&(d['burial']<=32)
            flux.append(dict(run=name,region=region,**stats(d,j)))
            for hi,lo in [(239,8),(239,110),(84,76),(65,60),(32,8),(29,26)]:
                if hi>=start:
                    continue
                i = d[region]&(d['burial']>=lo)&(d['burial']<=hi)
                a = regions(e['pos'])[region]&(e['burial']>=lo)&(e['burial']<=hi)
                windows.append(dict(run=name,region=region,hi=hi,lo=lo,earth=e['area'][a].sum()/1.e6,
                                    **stats(d,i)))
                if region=='global':
                    for x,y in ((901,301),(901,659),(926,301)):
                        match = a&(e['donor']==x)&(e['host']==y)
                        for down,over in [(x,y),(y,x)]:
                            pair = i&(d['donor']==down)&(d['host']==over)
                            pairs.append(dict(run=name,hi=hi,lo=lo,lower=down,upper=over,
                                              earth=e['area'][match].sum()/1.e6 if x==down else 0,
                                              **stats(d,pair)))
        local = OUT/name
        with patch.multiple(earth241,OUT=local,FULL=path,records=lambda *_:log):
            earth241.lowlands(g)
        series = table(local,'earth-lowlands')
        for old,now in zip([r for r in series if r['t']=='40'],[r for r in series if r['t']=='0'],strict=True):
            assert old['region']==now['region'] and old['mode']==now['mode']
            sea,relative,earth = [float(now[k])-float(old[k]) for k in ('sea','model_m','earth_m')]
            tracks.append(dict(run=name,region=old['region'],mode=old['mode'],n=old['n'],
                               ground=sea+relative,sea=sea,relative=relative,earth=earth))
    for name,data in [('balance',runs),('flux',flux),('ground',ground),('gravity',gravity),('surface',surface),
                      ('lowlands',tracks),('pairs',pairs),('windows',windows)]:
        save(OUT/f'{name}.csv',data)


def confirmation(extra):
    e = trench()
    rows = []
    for start,host in [(64,301),(30,659)]:
        name = f'keep{start}'
        early = OUT/name
        log = records(early,[start])
        balance(early,list(log.values()))
        samples = {(int(r['grid']),int(r['site'])) for r in table(OUT/'history',f'follow-{start}')
                   if int(r['t'])==start-1}
        assert len(samples)==(9 if start==64 else 16)
        for label in ['history',name,*extra]:
            arm = f'tri{start}' if label=='junction' else label
            path = OUT/arm
            times = records(path,[start if arm==name or label=='junction' else 250])
            if label=='junction':
                balance(path,list(times.values()))
            if label in extra:
                # Other histories have different addresses even at the same world locations.
                prior = OUT/'continuous' if label=='junction' else path
                samples = {(int(r['grid']),int(r['site'])) for r in table(prior,f'follow-{start}')
                           if int(r['t'])==start-1}
            for a,b in [(901,host),(host,901)]:
                j = ((e['donor']==a)&(e['host']==b)&(e['burial']>=start-4)&(e['burial']<start))
                area = positive_sites = tracked = 0
                for t in log:
                    ids = times[t]['ids']
                    with np.load(path/f'loss-{t:03}.npz') as f:
                        k = (np.isin(f['down'],[int(q) for q,r in ids.items() if r==a])
                             &np.isin(f['over'],[int(q) for q,r in ids.items() if r==b])
                             &(-f['entry']>=start-4)&(-f['entry']<start))
                        area += f['area'][k].sum()/1e6
                        seen = np.array([(u,v) in samples for u,v in zip(f['down'][k],f['site'][k])],bool)
                        positive_sites += seen.sum()
                        tracked += f['area'][k][seen].sum()/1e6
                rows.append(dict(run=arm,hi=start-1,lo=start-4,lower=a,upper=b,km2=area,
                                 earth=e['area'][j].sum()/1e6,positive=positive_sites,sample_area=tracked))
    save(OUT/'confirmation.csv',rows)


if __name__=='__main__':
    g = CubeSphere(217)
    if sys.argv[1]=='contacts':
        contacts(g,*sys.argv[2:5],extra=sys.argv[5:])
    elif sys.argv[1]=='cohort':
        cohorts(g,OUT/sys.argv[2])
    elif sys.argv[1]=='confirmation':
        confirmation(sys.argv[2:])
    else:
        effects(g,['control',*sys.argv[1:]])
