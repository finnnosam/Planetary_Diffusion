"""Compare the largest changes to reconstructed supply on the same plate pairs and dates."""
import numpy as np
from earth244 import OUT, fields, kernels, metrics, R, save
from parcels244 import data, deposit, RADII, available, coords
from pair234 import E3

PAIRS = [(902,101),(926,301)]


def select(d,pair):
    return (d['donor']==pair[0])&(d['host']==pair[1])


def subset(d,j):
    return {k:v[j] for k,v in d.items()}


def nearest(d,e,t,ref):
    # Arc midpoints spaced at most half a degree apart.
    index = np.full(len(t),-1)
    km = np.full(len(t),np.inf)
    order = np.argsort(t)
    for a in np.unique(e['burial'][ref]):
        j = np.flatnonzero(ref&(e['burial']==a))
        i = order[slice(*np.searchsorted(t,[a,a+1],sorter=order))]
        if not len(i):
            continue
        at = (d['pos'][i]@e['pos'][j].T).argmax(1)
        dist = np.linalg.norm(d['pos'][i]-e['pos'][j[at]],axis=1)
        km[i] = 2*R/1e3*np.arcsin(dist/2)
        index[i] = j[at]
    return index,km


def match(d,e,pair,name):
    ref = select(e,pair)
    p = select(d,pair)
    with np.load(E3/'trenches.npz') as f:
        raw = (f['sub_pid']==pair[0])&(f['over_pid']==pair[1])&(f['conv_mm_yr']>0)
        dates = f['t'][raw]
        area = f['length_km'][raw]*f['conv_mm_yr'][raw]
    for clock in ('entry','table'):
        t = d['burial'].copy()
        if clock=='table' and name!='earth':
            t += (d['source']==1)
        at,km = nearest(d,e,t,ref)
        near = km<=150
        for lo,hi in [(0,249),(100,124),(75,99),(125,149),(150,174),(175,199)]:
            w = (t>=lo)&(t<=hi)
            sel = w&p
            m = sel&near
            ix = at[m]
            a = d['area'][m]
            def avg(x):
                return np.average(x,weights=a) if a.sum() else None
            def total(i):
                return d['area'][i].sum()/1e6
            latlon = coords(d['pos'][m])
            yield dict(run=name,down=pair[0],over=pair[1],clock=clock,lo=lo,hi=hi,
                       closed=area[(dates>=lo)&(dates<=hi)].sum(),pair=total(sel),
                       corridor=total(w&near),matched=total(m),distance=avg(km[m]),
                       lon=avg(latlon[0]),lat=avg(latlon[1]),
                       age=avg(d['age'][m]),ref_age=avg(e['age'][ix]),
                       speed=avg(d['speed'][m]*1000),ref_speed=avg(e['speed'][ix]*1000),
                       lag=avg((d['burial']-d['confirmation'])[m]) if 'confirmation' in d else None)


def main():
    e = data('earth')
    k = kernels(tuple(RADII))[1]
    rows,tests = [],[]
    for name in ['earth',*(u for u,_,_ in available())]:
        d = data(name)
        profile = name=='profile'
        x = deposit(d,profile)[0]
        def record(tag,y):
            n,h,_,_ = fields(k,y)
            tests.append(dict(run=name,test=tag,**metrics(n,h.sum(0))))
        record('as delivered',x)
        both = x.copy()
        for pair in PAIRS:
            rows.extend(match(d,e,pair,name))
            if name=='earth':
                continue
            own = deposit(subset(d,select(d,pair)),profile)[0]
            reference = deposit(subset(e,select(e,pair)),profile)[0]
            record(str(pair[0]),x+reference-own)
            both += reference-own
        if name!='earth':
            record('both',both)
    save(OUT/'matches.csv',rows)
    save(OUT/'replace.csv',tests)


if __name__=='__main__':
    main()
