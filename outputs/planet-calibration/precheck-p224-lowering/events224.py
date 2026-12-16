"""Youngest substantial ground losses and their fixed-water surface controls."""
import numpy as np
from process224 import series, NAMES, save, OUT, wmedian, read


def descents(h, reversal=25.):
    """Youngest first. Ignore reversals smaller than the specified relief (metres)."""
    low = high = 0
    for t in range(1,len(h)):
        if h[t] > h[high]:
            high = t
        if h[high]-h[t] >= reversal and h[high]-h[low] >= reversal:
            yield high,low
            high = low = t
        elif h[t] < h[low]:
            high = low = t
    if h[high]-h[low] >= reversal:
        yield high,low


def interval(a,x,n,o,y):
    m = a['region']==n
    w = a['area'][m]
    def mean(z):
        return np.average(z[m],weights=w)
    def change(z):
        return mean(z[y]-z[o])
    def percent(sel):
        return 100*mean(sel)
    d = x['ground'][y]-x['ground'][o]
    pair = x['exact'][y]&x['exact'][o]
    strict = pair & (a['key'][y]==a['key'][o]) & x['cont'][y] & x['cont'][o]
    j = m&strict
    r = dict(region=NAMES[n],older=o,younger=y,sites=m.sum(),area=w.sum(),
             median=wmedian(d[m],w),falling=percent(d<0),fall50=percent(d<=-50),
             strict_area=percent(strict),strict_drop=np.average(d[j],weights=a['area'][j]) if j.any() else np.nan,
             switched=percent(a['key'][o]!=a['key'][y]),continental=percent(x['cont'][y]&x['cont'][o]))
    for k in ['ground','sea','z','smooth','base','bare','sed_support','air','swell','wet_extra','thermal',
              'dry_thermal','no_slab','no_sea','no_extra','plain_sea','no_sed','bare_sea','flat','thick',
              'sed','wet_effect','slab_effect','sed_effect','load_effect','modern_air','raw','marine']:
        r[k] = change(x[k])
    for k in ['z','raw','marine']:
        r[k+'_before'] = percent(x[k][o]<=0)
        r[k+'_after'] = percent(x[k][y]<=0)
    crossed = (x['z'][o]>0)&(x['z'][y]<=0)
    r['new_wet'] = percent(crossed)
    r['ground_sufficient'] = percent(crossed & (x['ground'][y]<=x['sea'][o]))
    r['sea_sufficient'] = percent(crossed & (x['ground'][o]<=x['sea'][y]))
    for k in ['erosion','flow','tect','rift','deposit','remap','sed_remap']:
        r[k] = mean(x[k][y:o].sum(0))
    np.testing.assert_allclose(r['ground'],sum(r[k] for k in ('bare','sed_support','air','swell','wet_extra','thermal')),atol=1e-7)
    np.testing.assert_allclose(r['z'],r['ground']-r['sea'],atol=1e-7)
    return r


def choose(a,x):
    rows = []
    assert (a['key']>=0).all()
    for n,name in enumerate(NAMES):
        m = a['region']==n
        w = a['area'][m]
        h = np.average(x['ground'][:,m],axis=1,weights=w)
        for o,y in descents(h):
            r = interval(a,x,n,o,y)
            rows.append(r)
            if r['ground']<=-50 and r['falling']>50:
                yield n,o,y
                break
    save(OUT/'episodes.csv',rows)


def interesting(a,x):
    events = list(choose(a,x))
    for n in range(len(NAMES)):
        m = a['region']==n
        h = np.average(x['ground'][:,m],axis=1,weights=a['area'][m])
        for y in np.flatnonzero(h[:-5]-h[5:]<=-50):
            if interval(a,x,n,y+5,y)['falling']>50:
                events.append((n,int(y+5),int(y)))
                break
    return events


def report():
    a,x = series()
    events = interesting(a,x)
    print(events)
    windows = []
    for n,name in enumerate(NAMES):
        for span in [1,5,10]:
            rows = [interval(a,x,n,y+span,y) for y in range(86-span)]
            windows.extend(rows)
            for label,match in [('latest',next((r for r in rows if r['ground']<=-min(10*span,50) and r['falling']>50),None)),
                                ('steepest',min(rows,key=lambda r:r['ground']))]:
                if match:
                    print(name,span,label,match['older'],match['younger'],
                          *[round(match[k],1) for k in ('ground','median','falling','air','wet_extra','base','thermal','sea')])
    save(OUT/'windows.csv',windows)
    save(OUT/'selected.csv',[interval(a,x,*event) for event in events])
    return events


if __name__ == '__main__':
    report()
