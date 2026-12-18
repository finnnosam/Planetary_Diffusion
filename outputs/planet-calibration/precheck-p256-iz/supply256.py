"""Recover sources of regional excess mass and model-side gravity terms."""
import numpy as np
from run256 import OUT,CODES,save
from global256 import synth, region,MODELS,observed
from match244 import data,nearest,select
from groups248 import centroid


def inputs():
    for model in MODELS:
        z,x,y = observed(model)
        yield model,z,x+y
    for code in CODES:
        with np.load(OUT/f'{code}-control'/'final.npz') as f:
            yield code,f['z'],f['full'][:-8]


def regional():
    cell,w = region(180)
    for name,z,x in inputs():
        for lo,hi in ((1000,1700),(1700,2500),(2500,2892)):
            a = x[(z>=lo)&(z<hi)].copy()
            a[:,0] = 0.
            maps = np.stack([synth(v,180) for v in a])
            for box in (19,23):
                area = (cell==box)*w
                p,n = [(area*v).sum()/area.sum() for v in (maps.clip(min=0),maps.clip(max=0))]
                yield dict(name=name,top=lo,box=box,positive=p,negative=n,net=p+n)


def grouped(code,ref):
    with np.load(OUT/f'{code}-control'/'origin.npz') as f:
        d = dict(f)
    for h,box in enumerate((19,23)):
        a = d['ans'][:,h]
        v = d['ans'][:,h+2]
        for split in ('pair','time'):
            labels = np.column_stack([d['donor'],d['host'],d['burial']//25*25 if split=='time' else np.zeros(len(a))])
            pairs,inv = np.unique(labels.astype(int),axis=0,return_inverse=True)
            mass = np.bincount(inv,weights=a)
            gravity = np.bincount(inv,weights=v)
            np.testing.assert_allclose([mass.sum(),gravity.sum()],[a.sum(),v.sum()])
            for group in np.argsort(-mass)[:10]:
                donor,host,lo = pairs[group]
                idx = np.flatnonzero((inv==group)&(a>0))
                if not len(idx):
                    continue
                def avg(u):
                    return np.average(u[idx],weights=a[idx],axis=0)
                x,y = centroid(avg(d['pos']))
                u,t = centroid(avg(d['cross']))
                row = dict(code=code,box=box,split=split,donor=donor,host=host,lo=lo,mass=mass[group],
                           share=mass[group]/a.sum(),gravity=gravity[group],all_gravity=v.sum(),
                           birth=avg(d['burial']),enter=avg(d['enter']),lon=x,lat=y,crosslon=u,crosslat=t)
                j,km = nearest(dict(pos=d['pos'][idx]),ref,d['burial'][idx],select(ref,(donor,host)))
                matched = idx[km<=150]
                row['matched'] = a[matched].sum()/mass[group]
                values = dict(site=np.nan,site_lon=np.nan,site_lat=np.nan,km=np.nan,age=np.nan,
                              ref_age=np.nan,speed=np.nan,ref_speed=np.nan)
                if len(matched):
                    i = matched[a[matched].argmax()]
                    l = np.searchsorted(idx,i)
                    k = j[l]
                    lon,lat = centroid(d['pos'][i])
                    values.update(site=d['burial'][i],site_lon=lon,site_lat=lat,km=km[l],
                                  age=d['age'][i],ref_age=ref['age'][k],
                                  speed=1000*d['speed'][i],ref_speed=1000*ref['speed'][k])
                yield dict(**row,**values)


if __name__=='__main__':
    save(OUT/'columns.csv',list(regional()))
    ref = data('earth')
    save(OUT/'sources.csv',[r for code in CODES for r in grouped(code,ref)])
