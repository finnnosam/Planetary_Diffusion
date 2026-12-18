"""Trace a signed change in gravity back to individual burial events, before parcel merges."""
import numpy as np
from earth244 import OUT, PATHS, records, fields, kernels, metrics, prod, rms, mf, L, R, save, regions
from budget244 import available, gradients, DEPTHS
from compare234 import ledger, trench, coords, DIP
from fixed230 import lower_mantle_depth

RADII = mf.load_radii(R,300e3)
FACTORS = mf.thermo_ratio((R-RADII)/1000)


def data(name):
    path = OUT/(name+'-events.npz')
    if not path.exists():
        d = trench() if name=='earth' else ledger(PATHS[name],250,0)
        if name!='earth':
            np.testing.assert_allclose(d['mass'].sum(),records(PATHS[name],[250])[0]['supplied'],rtol=1.e-11)
        np.savez(path,**{k:d[k] for k in ('mass','burial','confirmation','age','area','speed',
                 'pos','direction','donor','host','source','cross') if k in d})
    with np.load(path) as f:
        return dict(f)


def transport(d,profile=False):
    u = d['burial']
    if 'confirmation' in d:
        u = np.where(d['confirmation']>0,u,0.)
    speed = d['speed']*1000*np.sin(DIP)
    h = np.minimum(u*speed,660)
    angle = (h*1000/np.tan(DIP)/R)[:,None]
    xyz = np.cos(angle)*d['pos']+np.sin(angle)*d['direction']
    time = np.maximum(0.,u-660/np.maximum(speed,1.e-30))
    if profile:
        z = h+lower_mantle_depth(np.full_like(time,660e3),time*1e6)/1e3-660
    else:
        z = h+time*12
    layer = np.floor((z-300)/50).astype(int)
    return xyz, layer


def deposit(d,profile=False,grad=None):
    xyz, layer = transport(d,profile)
    x = np.zeros((len(RADII),len(L)),complex)
    score = np.zeros(len(layer))
    for j,r in enumerate(RADII):
        take = layer==j
        if take.any():
            w = d['mass'][take]*FACTORS[j]/r**2
            x[j] = mf.point_alm(xyz[take],w,31)
            if grad is not None:
                score[take] = mf.synthesis(grad[j],31,xyz[take])*w/(4*np.pi)
    if grad is not None:
        np.testing.assert_allclose(score.sum(),prod(x,grad),atol=1.e-9)
    return x,score,layer


def aggregate(d,score,layer):
    lon,lat = coords(d['pos'])
    age = d['burial'].astype(int)//25*25
    def group(key,bins):
        values,inv = np.unique(bins,return_inverse=True)
        def add(q):
            return np.bincount(inv,weights=q)
        a = add(d['area'])
        for val,m,w,f,s,v,deep in zip(values,add(d['mass']),a,add(d['age']*d['area'])/a,
                add(score),add(d['speed']*1000*d['area'])/a,add(score*((layer>=28)&(layer<len(RADII))))):
            yield dict(group=key,bin=str(val),kg=m,km2=w/1e6,age=f,mm_yr=v,score=s,deep=deep)
    pair = d['donor'].astype(np.int64)*100000+d['host']
    for key,bins in [('burial',age),('pair',pair),('time_pair',age*10**10+pair),
                     ('box',np.floor(lat/30)*1000+np.floor(lon/30))]:
        yield from group(key,bins)
    for name,take in regions(d['pos']).items():
        if name!='global':
            yield from group(name,take)


def main():
    k = kernels(tuple(RADII))[1]
    n = {}
    for key,r,x in available():
        np.testing.assert_array_equal(r,RADII)
        n[key] = k.geoid(x)
    g = gradients(n['control'],n['continuity'])['chambat']
    grad = k.geoid_kernels()[0][L].T*g
    rows,detail = [],[]
    for name in [*n,'earth']:
        d = data(name)
        for profile in (False,True):
            x,score,layer = deposit(d,profile,grad)
            v,h,s,_ = fields(k,x)
            row = dict(run=name,profile=profile,n=len(score),area=d['area'].sum()/1e6,
                       mass=d['mass'].sum(),score=score.sum(),**metrics(v,h.sum(0)),
                       merge=prod(n[name]-v,g) if name in n and profile==(name=='profile') else None)
            rows.append(row)
            print(name,profile,len(score),np.round([row[i] for i in ('chambat_VR','rms','score')],5),row['merge'])
            if not profile:
                detail.extend(dict(run=name,**r) for r in aggregate(d,score,layer))
                np.savez(OUT/(name+'-parcel.npz'),score=score,layer=layer)
    save(OUT/'unmerged.csv',rows)
    save(OUT/'origin.csv',detail)
    for key in ('burial','pair','time_pair','box'):
        def select(name):
            return {r['bin']:r['score'] for r in detail if r['run']==name and r['group']==key}
        a,b = select('control'),select('continuity')
        print(key, sorted([(round(b.get(i,0)-a.get(i,0),5),i) for i in a.keys()|b.keys()])[:9])


if __name__=='__main__':
    main()
