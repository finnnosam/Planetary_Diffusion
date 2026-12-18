"""Match the dominant younger circulation sources to contemporaneous trenches."""
import numpy as np
from pressure253 import OUT, save
from path250 import data, nearest, select
from groups248 import centroid


def summarize(src,ref):
    dest = src.parent
    with np.load(src) as f:
        v = f['ans']
    with np.load(dest/'trench.npz') as f:
        d = dict(f)
    valid = (d['enter']>=0)&(d['enter']<125)
    np.testing.assert_array_equal(v[~valid],0.)
    pairs,idx = np.unique(np.stack([d['donor'],d['host']],axis=1).astype(int),axis=0,return_inverse=True)
    totals = np.stack([np.bincount(idx.ravel(),weights=a) for a in v.T],axis=1)
    np.testing.assert_allclose(totals.sum(0),v.sum(0),atol=1.e-8)
    check = set(np.argsort(totals[:,0])[:6])|set(np.argsort(totals[:,1])[:6])
    for k,(pair,(dz,dy)) in enumerate(zip(pairs,totals)):
        if abs(dz)+abs(dy)==0:
            continue
        i = np.flatnonzero(valid&(idx.ravel()==k))
        def avg(a):
            return np.average(a,weights=abs(v[i,0]))
        extra = dict(coverage=None,km=None,age=None,ref_age=None,speed=None,ref_speed=None,
                     time=None,lon=None,lat=None,offset=None)
        if k in check and abs(v[i,0]).sum()>0:
            j,dist = nearest(dict(pos=d['pos'][i]),ref,d['burial'][i],select(ref,pair))
            ok = dist<=150
            extra['coverage'] = avg(ok)
            if ok.any() and abs(v[i[ok],0]).sum()>0.:
                i,j,dist = i[ok],j[ok],dist[ok]
                pick = v[i,0].argmin()
                p = i[pick]
                lon,lat = centroid(d['pos'][p])
                extra.update(km=avg(dist),age=avg(d['age'][i]),ref_age=avg(ref['age'][j]),
                             speed=avg(d['speed'][i])*1000,ref_speed=avg(ref['speed'][j])*1000,
                             time=d['burial'][p],lon=lon,lat=lat,offset=dist[pick])
        yield dict(name=dest.name,donor=pair[0],host=pair[1],depth=dz,north=dy,**extra)


def unmatched(path,ref):
    with np.load(path) as f:
        w = f['ans'][:,0]
    with np.load(path.parent/'trench.npz') as f:
        d = dict(f)
    i = np.flatnonzero(select(d,(926,301))&(w!=0))
    pts,t = dict(pos=d['pos'][i]),d['burial'][i]
    _,dist = nearest(pts,ref,t,select(ref,(926,301)))
    k,alt = nearest(pts,ref,t,ref['donor']==926)
    labels = np.where(dist<=150,301,np.where(alt<=150,ref['host'][k],-1))
    for label in np.unique(labels):
        j = i[labels==label]
        hit = j[w[j].argmin()]
        lon,lat = centroid(d['pos'][hit])
        yield dict(name=path.parent.name,host=int(label),count=len(j),depth=w[j].sum(),
                   share=abs(w[j]).sum()/abs(w[i]).sum(),t=d['burial'][hit],lon=lon,lat=lat)


def main():
    ref = data('earth')
    cases = sorted(OUT.glob('*/drivers.npz'))
    assert len(cases)==6
    rows = [r for p in cases for r in summarize(p,ref)]
    save(OUT/'origins.csv',rows)
    save(OUT/'hosts.csv',[r for p in cases if p.parent.name.startswith('local') for r in unmatched(p,ref)])
    for p in cases:
        name = p.parent.name
        d = sorted([r for r in rows if r['name']==name],key=lambda r:r['depth'])
        print(name,[(int(r['donor']),int(r['host']),round(r['depth']),round(r['north'])) for r in d[:4]])


if __name__=='__main__':
    main()
