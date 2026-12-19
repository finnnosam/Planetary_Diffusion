"""Counterfactual evaluation at fixed thermal inventory and actual depths."""
from common263 import (CODES,PRIOR,OUT,inputs,np,save,grid,prod,rms)
from score262 import columns,reference
from variants263 import NAMES,directory,profile
from evaluate263 import box,evaluate
from parcels244 import transport


def combine(lon,lat):
    z = lat[:,2]
    a = np.arctan2(lon[:,1],lon[:,0])
    r = np.sqrt(np.maximum(0.,1.-z*z))
    return np.stack([np.cos(a)*r,np.sin(a)*r,z],axis=1)


def analyze(code,name,file,rows):
    n = int(file.stem.split('-')[3])
    d = inputs(code)
    g = grid(n,'open',profile(name))
    with np.load(file) as f:
        p,z,ids,peak,live = [f[k] for k in ('pos','z','ids','maximum','live')]
        x = f['x'][0]
    take = peak>0
    m = live[take]*d['mass'][ids[take]]
    p,z,ids = p[take],z[take],ids[take]
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    trench = d['pos'][ids]
    rest = x-g.loads(p,z,m)
    np.testing.assert_allclose(combine(p,p),p,atol=1.e-8)
    for key,pts in [('actual',p),('entry',entry),('trench',trench),
                    ('restoreLon',combine(entry,p)),('restoreLat',combine(p,entry))]:
        v = rest+g.loads(pts,z,m)
        np.testing.assert_allclose(v[:,0],x[:,0],atol=.001)
        deep = v[(g.z>=1700.e3)&(g.z<2500.e3)].sum(0)
        base = v[g.z>=2500.e3].sum(0)
        a = evaluate(g.k,v)
        rows.append(dict(code=code,name=name,n=n,mode=key,**columns(g.z/1.e3,v),
                         basecar=np.vdot(box('carib'),base).real,atl_long=np.vdot(box('atl'),deep).real,
                         **{k:prod(deep,r)/rms(deep)/rms(r) for k,r in reference.items()},
                         chambat=a['chambat_VR'],nakiboglu=a['nakiboglu_VR'],rms=a['rms'],long_m=a['long_m']))


if __name__=='__main__':
    rows = []
    for name in NAMES:
        folder = directory(name) if name!='sh08' else PRIOR
        for code in CODES:
            for file in sorted(folder.glob(code+'-limited-262-*-*-2048-open.npz')):
                analyze(code,name,file,rows)
    save(OUT/'geometry.csv',rows)
