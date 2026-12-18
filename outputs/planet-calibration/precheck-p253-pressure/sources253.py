"""Additive present locations, deposition times and trench origins for degree four."""
import numpy as np
from pressure253 import OUT, R, save
from trace253 import KEYS


def grouped(v,**labels):
    # Each row is one grid cell or one original burial event. Preserve
    # opposing signs until after projecting against the fixed observations.
    vec = np.concatenate([v,v[:,1:3].clip(min=0),v[:,1:3].clip(max=0)],axis=1)
    fields = (*KEYS,'pos1','pos2','neg1','neg2')
    a,idx = np.unique(np.stack(list(labels.values()),axis=-1),axis=0,return_inverse=True)
    sums = np.stack([np.bincount(idx.ravel(),weights=p) for p in vec.T],axis=1)
    np.testing.assert_allclose(sums.sum(0),vec.sum(0),rtol=1.e-9,atol=1.e-10)
    for label,values in zip(a,sums):
        yield dict(zip(labels,label),**dict(zip(fields,values)))


def locate(path):
    with np.load(path) as f:
        z = (R-f['r'])/1.e3
        v = f['value']
    n = v.shape[1]
    lat = 90-(np.arange(n)+.5)*180/n
    lon = (np.arange(2*n)*180/n+180)%360-180
    yy,xx = np.meshgrid(lat,lon,indexing='ij')
    areas = dict(south=(yy//30*30).astype(int).ravel(),west=(xx//60*60).astype(int).ravel())
    size = len(KEYS)
    region = list(grouped(v.sum(0).reshape(-1,size),**areas))
    depth = list(grouped(v.sum((1,2)),top=np.floor(z/100).astype(int)*100))
    total = next(grouped(v.reshape(-1,size),all=np.zeros(v[...,0].size,int)))
    return region,depth,total


def main():
    tables = {k:[] for k in ('regions','depth','net','age','pairs','windows')}
    for path in sorted(OUT.glob('*/location.npz')):
        name = path.parent.name

        def add(key,rows):
            tables[key].extend(dict(name=name,**r) for r in rows)

        region,depth,total = locate(path)
        add('regions',region)
        add('depth',depth)
        add('net',[total])
        src = path.parent/'trench.npz'
        if not src.exists():
            continue
        with np.load(src) as f:
            v = f['ans']
            pair = {k:f[k].astype(int) for k in ('donor','host')}
            age = (f['burial']//25*25).astype(int)
            np.testing.assert_allclose(v.sum(0),[total[k] for k in KEYS],rtol=1.e-9,atol=1.e-10)
        add('age',grouped(v,start=age))
        add('pairs',grouped(v,**pair))
        add('windows',grouped(v,start=age,**pair))
    for key,rows in tables.items():
        if rows:
            save(OUT/(key+'.csv'),rows)


if __name__=='__main__':
    main()
