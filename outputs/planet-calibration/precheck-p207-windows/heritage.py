"""Rewind the donors supplying two exceptionally large collision credits."""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_atlas import save,coords
from scripts.earth_window_read import Regions
from scripts.earth_windows import CACHE, OUT, ROOT, forced
from scripts.earth_event_paths import find,previous
from supply import group,KINDS
from destinations import world


def hills(region,t,plate,d,e,inv,ix,r):
    p = r.paths
    g = r.g
    q = r.masks[region]&(p['key'][t]>=0)
    area = r.a[q].sum()
    collapsed,back = np.unique(p['key'][t,q],return_inverse=True)
    coef = np.bincount(back,weights=r.a[q])/area/(g.area[collapsed%g.size]/1e9)
    k = e['destination']
    j = np.searchsorted(collapsed,k).clip(max=len(collapsed)-1)
    weights = np.where((e['age']==t)&(k==collapsed[j]),coef[j],0.)
    fraction = np.bincount(ix,weights=weights*e['weight'],minlength=inv.max()+1)
    v = fraction[inv]*sum(d[key] for key in KINDS)
    ok = (v>0)&(d['donor']==plate)
    return dict(label=np.full(ok.sum(),region),age=d['age'][ok],under=d['under'][ok],
                key=d['key'][ok],target=d['receiving'][ok],credit=v[ok],impact=d['impact'][ok])


def trace():
    f = OUT/'collision-150'
    g = CubeSphere(217)
    r = Regions(g)
    d = dict(np.load(f/'donors.npz'))
    e = dict(np.load(f/'deliveries.npz'))
    inv,ix,_ = group(g,d,e)
    parts = [hills('Australia',141,701,d,e,inv,ix,r)]
    for t in range(146,140,-1):
        parts.append(hills('Parana',t,919,d,e,inv,ix,r))
    b = {k:np.concatenate([a[k] for a in parts]) for k in parts[0]}
    del d,e,r
    birth = dict(np.load(OUT/'birth-200-control/donors.npz'))
    x,y = coords(g.xyz)
    arr = b['age']
    active = np.full(len(arr),-1)
    rows = []
    prior = {}
    for t in range(int(arr.min()),251):
        with np.load(CACHE/f'address-{t:03}.npz') as a:
            if t:
                active[~find(np.cumsum(a['live']),active)[1]] = -1
            j = world(g,a,active)
            pid = np.where(active>=0,a['host'][np.searchsorted(a['ids'],active//g.size)],-1)
            buried = np.isin(active,a['buried'])
            if t in (141,142,143,144,145,146,147,148,149,150,160,170,180,190,199,200,201,210,225,240,250):
                if t<=240:
                    lab,vec,_ = forced.load_stage(ROOT/'stages',t,g)
                    wanted = np.where(active>=0,lab[j],-1)
                else:
                    wanted=pid
                unfilled = np.isin(active,birth['eligible']) & ~np.isin(active,birth['old'])
                prior[str(t)] = active.copy()
                for age in np.unique(arr):
                    for name in ['Australia','Parana']:
                        use = (arr==age)&(b['label']==name)&(active>=0)
                        if not use.any():
                            continue
                        weights = b['credit'][use]
                        def mode(v):
                            u,ix = np.unique(v[use],return_inverse=True)
                            return u[np.bincount(ix,weights=weights).argmax()]
                        rows.append(dict(impact_age=age,age=t,region=name,credit=weights.sum(),
                                         host=mode(pid),target=mode(wanted),buried=weights@buried[use],
                                         mismatched=weights@(pid!=wanted)[use],
                                         wanted801=weights@(wanted==801)[use],
                                         wanted201=weights@(wanted==201)[use],
                                         rejected=weights@unfilled[use] if t==200 else np.nan,
                                         lon=np.average(x[j[use]],weights=weights),
                                         lat=np.average(y[j[use]],weights=weights)))
            if t==250:
                break
            active[arr==t] = b['key'][arr==t]
            active[~find(np.cumsum(a['entered']),active)[1]] = -1
            active = previous(active,a['moves'])
    save(f/'origins.csv',rows)
    np.savez_compressed(f/'ancestry.npz',**b,**prior)
    for a in rows:
        if a['age'] in (142,143,144,145,146,147,150,199,200,250) and a['region']=='Australia':
            print(a['age'],a['host'],a['target'],*[round(float(a[k]),2) for k in
                  ('credit','buried','mismatched','rejected','lon','lat')])


if __name__=='__main__':
    trace()
