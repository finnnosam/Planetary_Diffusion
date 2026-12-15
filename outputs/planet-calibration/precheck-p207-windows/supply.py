"""From the actual collision budgets to regional world and material readers."""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT
from scripts.earth_event_atlas import save,coords

KINDS = ['crust','cover','arc','scraped']


def group(g,d,e):
    # One arrival may be paid for by more than one donor. Split it
    # according to the volume fractions, without counting the credit twice.
    key,inv = np.unique(d['age']*g.size+d['impact'],return_inverse=True)
    j = np.searchsorted(key,e['age']*g.size+e['impact'])
    assert np.array_equal(key[j],e['age']*g.size+e['impact'])
    sums = {k:np.bincount(inv,weights=d[k])[j]*e['weight'] for k in KINDS}
    np.testing.assert_allclose(sum(sums.values()),e['incoming'],atol=1.e-5,rtol=1.e-7)
    return inv,j,sums


def basins(g):
    r = Regions(g)
    f = OUT/'collision-150'
    e = dict(np.load(f/'deliveries.npz'))
    d = dict(np.load(f/'donors.npz'))
    inv,ix,vol = group(g,d,e)
    x,y = coords(g.xyz)
    p = r.paths
    rows = []
    origins = []
    for t in sorted(np.unique(e['age']),reverse=True):
        part = e['age']==t
        j = e['site'][part]
        k = e['destination'][part]
        receipt = ix[part]
        amounts = {key:a[part] for key,a in vol.items()}
        for name in ['Australia','Amazon','Parana','Australia_higher','Parana_higher','Europe']:
            q = r.masks[name] & (p['key'][t]>=0)
            area = r.a[q].sum()
            w = p['world'][t,q]
            key = p['key'][t,q]
            for frame,src,dest in [('world',w,j),('material',key,k)]:
                unique,back = np.unique(src,return_inverse=True)
                coef = np.bincount(back,weights=r.a[q])/area/(g.area[unique%g.size]/1e9)
                l = np.searchsorted(unique,dest).clip(max=len(unique)-1)
                weights = np.where(dest==unique[l],coef[l],0.)
                credit = {key:weights@v for key,v in amounts.items()}
                total = sum(credit.values())
                distance = e['cost_km'][part]
                loss = (e['disappears'][part])|(k<0)
                paid = weights*e['incoming'][part]
                source = np.bincount(receipt,weights=weights*e['weight'][part],minlength=inv.max()+1)
                dshare = source[inv]*sum(d[key] for key in KINDS)
                np.testing.assert_allclose(total,dshare.sum(),atol=1.e-4)
                rows.append(dict(age=t,region=name,frame=frame,mean=total,**credit,
                                 lost=paid[loss].sum(),near=paid[distance<100].sum(),
                                 far=paid[distance>=1200].sum(),peak_share=dshare.max()/total if total else 0.))
                if total<5:
                    continue
                for pid in np.unique(d['donor'][dshare>0]):
                    chosen = (d['donor']==pid)&(dshare>0)
                    gain = dshare[chosen]
                    where = d['impact'][chosen]
                    hj = np.flatnonzero(chosen)[np.argmax(gain)]
                    origins.append(dict(age=t,region=name,frame=frame,plate=pid,receiving=d['receiving'][hj],
                                        donors=len(gain),mean=gain.sum(),largest=gain.max(),peak_key=d['key'][hj],
                                        lon=x[d['impact'][hj]],lat=y[d['impact'][hj]],
                                        lat_mean=np.average(y[where],weights=gain)))
    save(f/'basins.csv',rows)
    save(f/'sources.csv',origins)
    print('age basin frame total/crust/sediment/volcanic/scraped <100/>1200 km')
    for a in rows:
        if a['mean']>150 and a['region'] in ('Australia','Parana','Amazon'):
            print(a['age'],a['region'],a['frame'],*[round(a[k],1) for k in ('mean',*KINDS,'near','far')])


def belt(g):
    f = OUT/'collision-30'
    d = dict(np.load(f/'donors.npz'))
    e = dict(np.load(f/'deliveries.npz'))
    trace = dict(np.load(f/'tracks.npz'))
    inv,ix,vol = group(g,d,e)
    x,y = coords(g.xyz)
    def inside(i):
        return (i>=0)&(x[i]>=73)&(x[i]<96)&(y[i]>=26)&(y[i]<36)
    rows = []
    loc = e['impact']
    for name,mask in dict(impact=inside(loc),assigned=inside(e['site']),
                          whole=(x[loc]>=68)&(x[loc]<101)&(y[loc]>=-2)&(y[loc]<45),
                          sampled=np.ones(len(loc),bool)).items():
        for key,v in vol.items():
            paid = v*mask
            def total(sel):
                return paid[sel].sum()/1.e6
            z = trace['modern']
            there = inside(z)
            rows.append(dict(sample=name,kind=key,from_source=paid.sum()/1e6,
                             lost=total(trace['lost']>=0),unread=total(e['destination']<0),
                             impact=total(inside(loc)),delivered=total(inside(e['site'])),
                             buried=total(trace['buried']),assigned=total(inside(trace['address'])),
                             modern=total(there),visible=total(there&~trace['buried']),
                             moved=total(trace['first_move']>=0),from_west=total(there&(x[loc]<75)),
                             from_east=total(there&(x[loc]>=96)),from_south=total(there&(y[loc]<26))))
    save(f/'belt-budget.csv',rows)
    for a in rows:
        if a['kind']=='crust':
            print(a['sample'],*[round(a[k],4) for k in ('from_source','lost','modern','visible','from_west','from_south')])


if __name__=='__main__':
    graph = CubeSphere(217)
    basins(graph)
    belt(graph)
