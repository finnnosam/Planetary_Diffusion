"""Sample seismic density at fixed depths beneath release and endpoint positions."""
from common263 import CODES,MODELS,OUT,PRIOR,inputs,np,mf,save,observed,D
from parcels244 import transport


def sample(model,z,p,scale):
    depth,fast,slow = observed(model)
    edges = np.r_[300,(depth[:-1]+depth[1:])/2,2891]
    field = (fast+slow)*scale/(np.diff(edges)*1000)[:,None]
    # Interpolate the signed density, not the integrated load of a shell.
    k = np.searchsorted(depth,z).clip(1,len(depth)-1)
    frac = ((z-depth[k-1])/(depth[k]-depth[k-1])).clip(0,1)
    out = np.zeros(len(z))
    for j in np.unique(k):
        idx = k==j
        out[idx] = (1-frac[idx])*mf.synthesis(field[j-1],31,p[idx])+frac[idx]*mf.synthesis(field[j],31,p[idx])
    return out


def analyze(code,rows):
    d = inputs(code)
    with np.load(PRIOR/f'{code}-limited-262-9-1-2048-open.npz') as f:
        use = (f['z']>=1700.e3)&(f['live']>0)
        ids,z,p,live = [f[k][use] for k in ('ids','z','pos','live')]
    z = z/1.e3
    w = d['mass'][ids]*live
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    restored = p.copy()
    restored[:,2] = entry[:,2]
    restored[:,:2] *= (np.sqrt(1-entry[:,2]**2)/np.linalg.norm(p[:,:2],axis=1))[:,None]
    pair = 10000*d['donor'][ids].astype(int)+d['host'][ids].astype(int)
    for scale,mask in [('long',(D>=2)&(D<=8)),('full',D>0)]:
        for model in MODELS:
            values = {k:sample(model,z,pos,mask) for k,pos in [('entry',entry),('actual',p),('latitude',restored)]}
            for a in (0,9260380,9190701,9190801,9020101):
                for lo in (-1,100,150,200):
                    match = (pair==a) if a else (pair>=0)
                    if lo>=0:
                        match &= (d['burial'][ids]>=lo)&(d['burial'][ids]<lo+50)
                    if not match.any():
                        continue
                    def mean(v):
                        return np.average(v[match],axis=0,weights=w[match])
                    def center(q):
                        x,y,h = mean(q)
                        return np.rad2deg([np.arctan2(y,x),np.arctan2(h,np.hypot(x,y))])
                    lon,lat = center(d['pos'][ids])
                    x,y = center(p)
                    rows.append(dict(code=code,model=model,scale=scale,pair=a,lo=lo,kg=w[match].sum(),depth=mean(z),
                                     lon=lon,lat=lat,nowlon=x,nowlat=y,**{k:mean(v) for k,v in values.items()}))


if __name__=='__main__':
    rows = []
    for code in CODES:
        analyze(code,rows)
    save(OUT/'sites.csv',rows)
