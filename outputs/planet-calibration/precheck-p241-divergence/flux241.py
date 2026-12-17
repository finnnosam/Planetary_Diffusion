"""Separate the policy change on old states from the history under the new policy."""
import numpy as np
from trace241 import OLD, FULL, OUT, LAST, read, regions, save, OUTPUTS
from compare237 import CONTACT
from compare235 import ledger, trench, nearest


def combined():
    older = ledger(OLD,250,25)
    late = ledger(CONTACT/'baseline',42,0)
    return {k:np.concatenate((v,late[k][late['confirmation']<25])) for k,v in older.items()}


def records(path, starts):
    return {r['age']:r for start in starts for r in read(path/f'replay-{start}.jsonl') if r['age']!=start}


def decorate(d, e):
    # Same entry-date lookup and parallel transport as pass 235.
    match = nearest(d,e,False)
    d.update({k:match[k] for k in ('km','opposed','angle','down_ref')})
    d.update(regions(d['pos']))
    return d


def stats(d,j):
    mass = d['mass'][j]
    bad = d['opposed'][j]
    near = d['km'][j]<=150
    cover = d['source'][j]>=5
    return dict(n=len(mass),area=d['area'][j].sum()/1e6,mass=mass.sum(),opposed=mass[bad].sum(),
                near_bad=mass[near&bad].sum(),covered_bad=mass[cover&bad].sum(),
                pct=100*mass[bad].sum()/mass.sum() if len(mass) else 0)


def onset(rows):
    for field in ('grid','removed','area','mass','opposed','pct','east_bad'):
        x,y = (np.array([r[field] for r in rows if r['arm']==a and r[field] is not None]) for a in ('old','full'))
        z = np.sign(y-x)
        z[abs(y-x)<(1 if field in ('grid','area') else 1.e-10*np.maximum(1,np.maximum(x,y)))] = 0
        for n in (1,5):
            j = np.flatnonzero(abs(np.convolve(z,np.ones(n),mode='valid'))==n)
            if j.size:
                i = j[0]
                print(field,n,249-i,x[i],y[i],y[i]-x[i])


def main():
    e = trench()
    ds = dict(old=decorate(combined(),e),full=decorate(ledger(FULL,250,0),e))
    logs = records(OLD,[250,85])
    logs.update(records(CONTACT/'baseline',[42]))
    logs.update(records(OUTPUTS/'earth-refill-237'/'copy-250',[250]))
    annual = []
    for arm,log in [('old',logs),('full',records(FULL,[250]))]:
        d = ds[arm]
        order = np.argsort(d['confirmation'])
        for t in range(249,-1,-1):
            r = log[t]
            i = order[slice(*np.searchsorted(d['confirmation'],[t,t+1],sorter=order))]
            row = stats(d,i)
            np.testing.assert_allclose(row['mass'],r['supply']['supplied_kg'],rtol=1.e-11)
            east = stats(d,i[d['East Asia'][i]])
            annual.append(dict(arm=arm,t=t,removed=r['supply']['removed'],grid=r['grid'] if t>=218 else None,
                               **row,east_bad=east['opposed'],east_area=east['area']))
    save(OUT/'annual.csv',annual)
    onset(annual)
    rows = []
    for start,end,hi,lo in [(100,70,84,76),(42,0,32,8)]:
        ds['restart'] = decorate(ledger(LAST/f'incoming-{start}',start,end),e)
        for arm,d in ds.items():
            j = (d['confirmation']<start)&(d['confirmation']>=end)&(d['burial']>=lo)&(d['burial']<=hi)
            for region in ('global','East Asia','Andes','other'):
                for source,mask in [('all',True),('visible',d['source']<5),('covered',d['source']>=5)]:
                    row = dict(start=start,arm=arm,region=region,source=source,**stats(d,j&d[region]&mask))
                    rows.append(row)
                    if region!='other' and source=='all':
                        print(start,arm,region,*[round(row[k]/scale,3) for k,scale in
                              zip(('area','mass','opposed','near_bad','covered_bad','pct'),(1e6,1e18,1e18,1e18,1e18,1))])
            keep = {k:v[j] for k,v in d.items()}
            np.savez(OUT/f'{arm}-{start}-flux.npz',**keep)
    save(OUT/'windows.csv',rows)


if __name__=='__main__':
    main()
