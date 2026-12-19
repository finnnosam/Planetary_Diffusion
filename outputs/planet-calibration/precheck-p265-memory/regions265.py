"""Areal contributions to the mismatch, plus the youngest slab term by donor."""
from audit265 import Audit,BANDS,CODES,OUT,file,supply,mf,np,save,J
from pulse264 import D
from wall262 import LIMIT,CUT


def quadrature(n):
    node,w = np.polynomial.legendre.leggauss(n)
    south,west = np.meshgrid(np.arange(-90,90,30),np.arange(-180,180,60),indexing='ij')
    phi = np.deg2rad(west.ravel()[:,None,None]+30*(node+1))
    # Integrate in latitude with the area weight to avoid polar endpoint singularities.
    lat = np.deg2rad(south.ravel()[:,None,None]+15*(node[:,None]+1))
    x,y,z = np.broadcast_arrays(np.cos(lat)*np.cos(phi),np.cos(lat)*np.sin(phi),np.sin(lat))
    area = np.deg2rad(30)*np.deg2rad(15)*w*w[:,None]*np.cos(lat)
    np.testing.assert_allclose(area.sum(),4*np.pi)
    return south.ravel(),west.ravel(),np.stack([x,y,z],axis=-1).reshape(-1,3),area


def boxes(a,x,n):
    south,west,p,area = quadrature(n)
    harmonic = (D>=2)&(D<=8)
    y20 = np.sqrt(5/(16*np.pi))*(3*p[:,2]**2-1)
    result = []
    for band in ('middle','deep'):
        lo,hi = BANDS[band]
        take = (a.g.z>=lo*1000)&(a.g.z<hi*1000)
        rows = [dict(band=band,west=w,south=s) for s,w in zip(south,west)]
        for key,load in x.items():
            v = (a.flow*take)@load
            rho = load[take].sum(0)/((hi-lo)*1000)
            def integrate(b,factor):
                return ((mf.synthesis(b*harmonic,31,p)*factor).reshape(area.shape)*area).sum((1,2))
            value = integrate(v,y20)
            mean = integrate(rho,1)/area.sum((1,2))
            np.testing.assert_allclose(value.sum(),v[J].real,atol=1.e-6,rtol=0.)
            for row,u,d in zip(rows,value,mean):
                row[key] = u
                row[key+'_density'] = d
        result.extend(rows)
    return result


def recent(a,code,rows):
    g = a.g
    d = supply(code,500)
    with np.load(file(code,500)) as f:
        ids = f['ids']
        t = (d['burial'][ids]<50)&(f['z']>=CUT)
        p,z,m = f['pos'][t],f['z'][t],d['mass'][ids[t]]*f['live'][t]
        ids = ids[t]
    j = g.index(z)
    scale = np.sqrt(5/(16*np.pi))*a.flow[j]*m*g.factor[j]/g.r[j]**2*np.minimum(1.,(LIMIT-z)/(.5*g.width))
    def contribution(pos):
        return scale*(3*pos[:,2]**2-1)
    flow,birth = contribution(p),contribution(d['pos'][ids])
    np.testing.assert_allclose(flow.sum(),a.flow@g.loads(p,z,m)[:,J].real,atol=1.e-6)
    pair = (d['donor'][ids]*100000+d['host'][ids]).astype(int)
    for group in np.unique(pair):
        for age in [-1,0,10,20,30,40]:
            use = pair==group
            if age>=0:
                use &= d['burial'][ids]//10==age//10
            if m[use].sum()==0:
                continue
            def mean(v):
                return np.average(v[use],weights=m[use],axis=0)
            x,y,h = mean(d['pos'][ids])
            rows.append(dict(code=code,donor=group//100000,host=group%100000,age=age,
                        flow=flow[use].sum(),birth=birth[use].sum(),kg=m[use].sum(),depth=mean(z)*.001,
                        lon=np.rad2deg(np.arctan2(y,x)),lat=np.rad2deg(np.arctan2(h,np.hypot(x,y)))))


if __name__=='__main__':
    a = Audit()
    x = a.obs.copy()
    rows = []
    for code in CODES:
        with np.load(file(code,500)) as f:
            x[code] = f['x'][0]
        recent(a,code,rows)
    low,high = [boxes(a,x,n) for n in (12,24)]
    err = max(abs(r[k]-s[k]) for r,s in zip(low,high) for k in x)
    print('maximum regional flow difference',err)
    assert err<1.e-6
    save(OUT/'regions.csv',high)
    save(OUT/'recent.csv',rows)
