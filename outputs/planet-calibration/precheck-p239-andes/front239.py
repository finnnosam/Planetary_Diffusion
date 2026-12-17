"""Replay the trench matcher at fixed positions against each arm's dated fronts."""
from lineage239 import cohorts, Counter
from trace239 import ARMS, OUT, ss, np, CubeSphere, save


def frames(arm,end):
    result = {}
    for t in range(41,end-1,-1):
        with np.load(OUT/arm/f'{t}.npz') as f:
            result[t] = {k:f[k] for k in ('cells','donor','host','rate','down','over','site','gone',
                                          'node','previous','cell','fresh','source','area','born','aliases')}
    return result


def checks(g,info,arm,end,selection):
    tests,summary = [],[]
    for p,i,b,t,u,w in selection:
        if p!=5 or min(t,u)<end:
            continue
        age = int(t if arm=='direction' else u)
        a = age
        chain = []
        while True:
            f = info[arm][a]
            j, = np.flatnonzero((f['down']==p)&(f['site']==i))
            assert f['gone'][j]==(a==age) and f['born'][j]==b
            if a==age:
                src = int(f['source'][j])
                charge = f['area'][j]/1e6
            chain.append((a,int(f['node'][j]),int(f['over'][j])))
            if f['fresh'][j]:
                chain.append((a+1,int(f['previous'][j]),int(f['over'][j])))
                break
            a+=1
        for step,(time,n,o) in enumerate(reversed(chain)):
            kind = ('last' if step==0 else 'first' if step==1 else 'final' if time==age else 'middle')
            tests.append(dict(arm=arm,site=int(i),t=int(t),u=int(u),km2=w,area=charge,source=src,
                              age=time,stage=kind,node=n,over=o))
    for time in sorted({r['age'] for r in tests},reverse=True):
        rows = [r for r in tests if r['age']==time]
        for name,tables in info.items():
            f = tables[time]
            aliases = dict(f['aliases'])
            sites = np.array([r['node'] for r in rows])
            lo = np.full(len(rows),aliases.get(5,5))
            hi = np.array([aliases.get(r['over'],r['over']) for r in rows])
            def check(host):
                return ss.match_trenches(g,sites,lo,host,f['cells'],f['donor'],f['host'],f['rate'],1.)
            hit,distance,reach = check(hi)
            alt,dist,limit = check(np.full(len(rows),aliases.get(42,42)))
            prefix = '' if arm==name else 'swap_'
            for j,r in enumerate(rows):
                r.update({prefix+k:v for k,v in dict(pair=f'{lo[j]}-{hi[j]}',dist=distance[j]/1e3,
                    reach=reach[j]/1e3,ok=int(distance[j]<=reach[j]),andean=int(dist[j]<=limit[j]),
                    cell=f['cells'][alt[j]] if alt[j]>=0 else -1,km=dist[j]/1e3,limit=limit[j]/1e3).items()})
    for r in tests:
        if r['stage']!='last':
            continue
        chain = [x for x in tests if (x['site'],x['t'])==(r['site'],r['t'])]
        active = [x for x in chain if x['stage']!='middle']
        assert any(x['ok'] for x in active)==(arm=='direction')
        assert next((dict(last=1,first=2,final=3)[x['stage']] for x in active if x['ok']),0)==r['source']
        summary.append(dict(arm=arm,site=r['site'],t=r['t'],u=r['u'],km2=r['km2'],area=r['area'],
                            source=r['source'],first_age=r['age']-1,first_over=r['over'],pair=r['pair'],
                            swap=int(any(x['swap_ok'] for x in active)),
                            target=int(any(x['andean'] for x in active)),
                            middle=int(any(x['ok'] for x in chain if x['stage']=='middle')),
                            later=int(any(x['andean'] for x in chain if x['stage']=='middle')),
                            best=min(x['km']-x['limit'] for x in active),
                            overs=','.join(str(x['over']) for x in chain[1:])))
    return tests,summary


def main(end=0):
    g = CubeSphere(217)
    info = {arm:frames(arm,end) for arm in ARMS}
    steps,rows = [],[]
    selection = cohorts(g)
    for arm in ARMS:
        a,b = checks(g,info,arm,end,selection)
        print(arm,len(b),Counter((r['pair'],r['swap'],r['target'],r['middle'],r['area']==0) for r in b).most_common(12))
        steps.extend(a)
        rows.extend(b)
    if end==0:
        save(OUT/'steps.csv',steps)
        save(OUT/'front.csv',rows)


if __name__=='__main__':
    main()
