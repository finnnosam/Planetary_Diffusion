"""What regional gravity error remains when the full circulation is re-solved?"""
import numpy as np
from run256 import OUT, CODES, save, mf
from compare256 import R, RADII, kernels, MODELS, prod, OBS, observed
from budget232 import L
from compare247 import band

BANDS = [(300,660),(660,1000),(1000,1700),(1700,2500),(2500,3000)]


def mask(x,lo,hi,n):
    # Integrate a degree-31 density field times each harmonic on the
    # spherical rectangle in longitude and sine of latitude.
    nodes,w = np.polynomial.legendre.leggauss(n)
    a,b = np.sin(np.radians([30.,75.]))
    z = (nodes+1)*(b-a)/2+a
    theta = np.radians((nodes+1)*(hi-lo)/2+lo)
    s = np.sqrt(1-z*z)
    xyz = np.stack([np.outer(s,np.cos(theta)),np.outer(s,np.sin(theta)),
                    np.outer(z,np.ones_like(s))],axis=-1).reshape(-1,3)
    weights = np.outer(w,w).ravel()*(b-a)*np.radians(hi-lo)/4
    return np.stack([mf.point_alm(xyz,weights*mf.synthesis(u,31,xyz),31) for u in x])


def parts(r,x):
    k = kernels('sh08',tuple(r))[1]
    x = x.copy()
    x[:,0] = 0.
    ans = {}
    for key,lo,hi in [('west',120,145),('east',145,220)]:
        v = mask(x,lo,hi,48)
        small = mask(x,lo,hi,32)
        assert np.linalg.norm((v-small)[:,L<=8])<1.e-7*np.linalg.norm(v[:,L<=8])
        for top,base in BANDS:
            ans[key,top] = band(k,v,top,base)
    for top,base in BANDS:
        ans['outside',top] = band(k,x,top,base)-ans['west',top]-ans['east',top]
    np.testing.assert_allclose(sum(ans.values()),k.geoid(x),atol=1.e-8)
    return ans


def table(code,model,a,b):
    x,y = sum(a.values()),sum(b.values())
    delta = {key:b[key]-a[key] for key in a}
    regions = dict(west=['west'],east=['east'],outside=['outside'],pacific=['west','east'],
                   world=['west','east','outside'])
    for correction,o in OBS.items():
        norm = prod(o,o)
        start = 1-prod(o-x,o-x)/norm
        end = 1-prod(o-y,o-y)/norm
        total = 0.
        for region,names in regions.items():
            for depth in [0,*[k[0] for k in BANDS]]:
                dx = sum(v for (key,z),v in delta.items() if key in names and depth in (0,z))
                alone = 1-prod(o-x-dx,o-x-dx)/norm
                share = prod(dx,2*o-x-y)/norm
                if depth and len(names)==1:
                    total += share
                if not depth and region=='world':
                    np.testing.assert_allclose(alone,end,atol=1.e-10)
                yield dict(code=code,model=model,correction=correction,region=region,depth=depth,
                           start=start,end=end,alone=alone,change=alone-start,share=share)
        np.testing.assert_allclose(total,end-start,atol=1.e-10,rtol=0)


if __name__=='__main__':
    models,rows = {},[]
    for model in MODELS:
        z,v,w = observed(model)
        models[model] = parts(R-z*1000,v+w)
    for code in CODES:
        with np.load(OUT/f'{code}-control'/'final.npz') as f:
            a = parts(np.r_[R-f['z']*1000,RADII[:8]],f['full'])
            np.testing.assert_allclose(sum(a.values()),f['y'][0],atol=1.e-8)
        for name,b in models.items():
            rows.extend(table(code,name,a,b))
    save(OUT/'regions.csv',rows)
