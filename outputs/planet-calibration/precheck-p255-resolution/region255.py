"""Signed source attribution on the combined positive support and deletion effects."""
import numpy as np
from run255 import R, OUT, base, CODES, KEYS, folder, read, save
from compare254 import LON, B, XYZ, centroid, mf, MODELS, observed


def image(z,x):
    rows = []
    for depth,a in zip(z,x,strict=True):
        if 1700<=depth<2500:
            a = a.copy()
            a[0] = 0.
            v = mf.synthesis(a,31,XYZ.reshape(-1,3)).reshape(LON.shape)
            rows.append(v*(1-depth*1000/R)**2)
    return np.stack(rows)


def center(raw):
    w = raw.clip(min=0).sum(0)*np.cos(B)
    if not w.any():
        return np.array([np.nan,np.nan,0.])
    x,y = centroid(np.einsum('ij,ijk->k',w,XYZ))
    return np.array([x%360,y,w.sum()/np.cos(B).sum()])


def distance(a,b):
    lon,lat = np.radians(np.stack([a[:2],b[:2]]).T)
    h = np.sin(np.diff(lat)[0]/2)**2+np.prod(np.cos(lat))*np.sin(np.diff(lon)[0]/2)**2
    return 2*R/1000*np.arcsin(np.sqrt(h))


def analyze(dest,refs,young):
    with np.load(dest/'final.npz') as f:
        z = (R-f['r'][:-8])/1000
        full = image(z,f['x'][:-8])
    with np.load(dest/('young.npz' if young else 'labels.npz')) as f:
        parts = {k:image(z,f[k]) for k in f.files}
    if young:
        parts['remainder'] = full-sum(parts.values())
    np.testing.assert_allclose(sum(parts.values()),full,atol=1.e-7,rtol=1.e-10)
    net = center(full)
    if not young:
        expected, = [v for v in read(base.OUT/'regions.csv') if v['name']==dest.name.replace('48x52','1')
                     and v['top']=='1700']
        np.testing.assert_allclose(net,[float(expected[k]) for k in ('lon','lat','column')],rtol=1.e-11)
    weight = (full>0)*np.cos(B)
    denom = (full*weight).sum()
    shares = {k:(x*weight).sum()/denom for k,x in parts.items()}
    np.testing.assert_allclose(sum(shares.values()),1.,atol=1.e-12,rtol=0)
    if young:
        parts['iza0'] = sum(parts[k] for k in ('100_124','75_99','0_74'))
    else:
        parts['all_iza'] = sum(parts[k] for k in ('tracked','iza200','iza125','iza0'))
        parts['all_far'] = parts['far125']+parts['far0']
    for k,x in parts.items():
        rest = center(full-x)
        own = center(x)
        row = dict(name=dest.name,group=k,lon=net[0],lat=net[1],column=net[2],
                   share=(x*weight).sum()/denom,own_lon=own[0],own_lat=own[1],
                   shift_lon=rest[0]-net[0],shift_lat=rest[1]-net[1],removed=1-rest[2]/net[2])
        for model,point in refs.items():
            row[model] = distance(point,net)
            row[model+'_delta'] = distance(point,rest)-row[model]
        yield row


if __name__=='__main__':
    refs = {}
    for model in MODELS:
        z,x,y = observed(model)
        refs[model] = center(image(z,x+y))
    rows = [row for l in (12,24) for c in CODES for k in KEYS
            for row in analyze(folder(c,k,48,1,l),refs,l==24)]
    save(OUT/'sources.csv',rows)
