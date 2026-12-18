"""Separate gross imports, exports and depth selection on identical samples."""
import numpy as np
from run257 import dest,OUT,save,CODES,masks
from compare257 import BOX,tile,base,L,R


def atlas(x):
    lon = np.degrees(np.arctan2(x[:,1],x[:,0]))%360
    lat = np.degrees(np.arcsin(np.clip(x[:,2],-1.,1.)))
    return np.floor((lat+90)/30)*6+np.floor(lon/60)


def trace(code,n):
    g = base.Thermal(n,1,L)
    folder = dest(code,n)
    z = (R-g.r[:-8])/1000
    with np.load(folder/'source.npz') as f:
        d = dict(f)
    a = []
    for seed in (257,258):
        with np.load(folder/f'sample-{seed}.npz') as f:
            a.append({k:f[k] for k in ('ev','idx','w','initial','pos','depth','start','hit')})
    m = {k:np.concatenate([p[k] for p in a]) for k in a[0]}
    ev,w = m['ev'],.5*m['w']
    age = d['burial'][ev]
    pair = masks(d)[:2].any(0)[ev]
    k,i,j = m['idx'].T
    _,ii,jj = m['initial'].T
    arr = tile(g)
    groups = dict(total=np.ones(len(w),bool),pair=pair)
    groups.update({str(t):pair&(age>=t)&(age<t+25) for t in range(0,250,25)})
    for mode,x,y,depth in [('native',arr[ii,jj],arr[i,j],np.where(k>=0,z[k],300.)),
                           ('exact',atlas(d['cross'][ev]),atlas(m['pos']),m['depth'])]:
        for region,box in BOX.items():
            pre,post = x==box,y==box
            deep = (depth>=1700)&(depth<2500)
            for name,take in groups.items():
                if not take.any():
                    continue
                final = deep&take&post
                def amount(test):
                    return w[take&test].sum()
                def mean(v):
                    return np.average(v[final],weights=w[final]) if final.any() else np.nan
                stay = amount(deep&pre&post)
                incoming = amount(deep&~pre&post)
                lost = amount(deep&pre&~post)
                np.testing.assert_allclose([stay+incoming,stay+lost],[amount(final),amount(deep&pre)])
                yield dict(code=code,n=n,mode=mode,region=region,group=name,
                           input=w[take].sum(),deep=amount(deep),entered=amount(pre),start=amount(pre&deep),
                           stay=stay,incoming=incoming,lost=lost,final=amount(final),mean_age=mean(age),
                           entry_ma=mean(m['start']),reach_ma=mean(m['hit'][:,0]),depth=mean(depth),
                           from_carib=amount(final&(x==22)),from_east=amount(final&(x==28)))


if __name__=='__main__':
    save(OUT/'arrivals.csv',[r for code in CODES for n in (48,64) for r in trace(code,n)])
