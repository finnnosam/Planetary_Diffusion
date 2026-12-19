"""Split global gravity changes between two coordinate changes in both orders."""
from common263 import CODES,OUT,PRIOR,inputs,np,mf,save,grid,prod,D,W
from budget232 import geoids
from geometry263 import combine,transport


def analyze(code,n,rows,spectral):
    file = PRIOR/f'{code}-limited-262-{n}-{n//9}-2048-open.npz'
    g = grid(n,'open')
    d = inputs(code)
    with np.load(file) as f:
        take = (f['maximum']>0)&(f['live']>0)
        p,z,ids,peak,live = [f[k][take] for k in ('pos','z','ids','maximum','live')]
        x = f['x'][0]
    m = live*d['mass'][ids]
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    coord = dict(actual=p,entry=entry,restoreLat=combine(p,entry),restoreLon=combine(entry,p))
    rest = x-g.loads(p,z,m)
    fields = {k:g.k.geoid(rest+g.loads(v,z,m)) for k,v in coord.items()}
    gains = g.k.geoid_kernels()[0]
    j = g.index(z)
    weight = m*g.factor[j]/g.r[j]**2*np.minimum(1.,(2891.e3-z)/(.5*g.width))
    lat0 = np.rad2deg(np.arcsin(abs(entry[:,2]).clip(0,1)))
    lat1 = np.rad2deg(np.arcsin(abs(p[:,2]).clip(0,1)))
    slab = (d['donor'][ids]==902)&(d['host'][ids]==101)
    band = np.searchsorted([660.e3,1700.e3,2500.e3],z,side='right')
    group = d['burial'][ids].astype(int)//50
    names = ['upper','middle','deep','base']
    for key,ref in geoids():
        work = dict(lat=np.zeros(len(j)),lon=np.zeros(len(j)))
        terms = dict(lat=np.zeros(len(D)),lon=np.zeros(len(D)))
        for name,before,after in [('lat','entry','restoreLon'),('lat','restoreLat','actual'),
                                  ('lon','entry','restoreLat'),('lon','restoreLon','actual')]:
            a,b = fields[before],fields[after]
            v = .5*(2*ref-a-b)/prod(ref,ref)*((D>=2)&(D<=8))
            terms[name] += (b-a).real*v.real*W/(4*np.pi)+(b-a).imag*v.imag*W/(4*np.pi)
            offset = np.zeros(len(j))
            for layer in np.unique(j):
                ix = j==layer
                u = gains[D,layer]*v
                offset[ix] = weight[ix]*(mf.synthesis(u,31,coord[after][ix])-mf.synthesis(u,31,coord[before][ix]))/(4*np.pi)
            np.testing.assert_allclose(offset.sum(),prod(b-a,v),atol=1.e-7)
            work[name] += offset
        meta = dict(code=code,n=n,ref=key)
        change = (prod(ref-fields['entry'],ref-fields['entry'])-prod(ref-fields['actual'],ref-fields['actual']))/prod(ref,ref)
        np.testing.assert_allclose(sum(v.sum() for v in work.values()),change,atol=1.e-7)
        for l in range(2,9):
            for order in range(l+1):
                idx = mf.alm_index(l,order,31)
                spectral.append(dict(**meta,degree=l,order=order,lat=terms['lat'][idx],lon=terms['lon'][idx]))
        masks = dict(all=np.ones(len(j),bool),equator=lat1<lat0,pole=lat1>=lat0,far=slab,other=~slab,
                     returnDeep=(band==2)&(peak>=2500.e3),firstDeep=(band==2)&(peak<2500.e3))
        for b,name in enumerate(names):
            masks[name] = band==b
            for who,ix in [('far',slab),('other',~slab),('equator',lat1<lat0),('pole',lat1>=lat0)]:
                masks[name+'_'+who] = (band==b)&ix
        for age in range(5):
            masks[str(age*50)] = group==age
        for tag,ix in masks.items():
            def mean(a):
                return np.average(a[ix],weights=m[ix]) if m[ix].sum() else 0.
            rows.append(dict(**meta,group=tag,kg=m[ix].sum(),initial=mean(lat0),final=mean(lat1),
                             lat=work['lat'][ix].sum(),lon=work['lon'][ix].sum()))


if __name__=='__main__':
    rows,spectral = [],[]
    for code in CODES:
        for n in (9,18):
            analyze(code,n,rows,spectral)
    save(OUT/'attribution.csv',rows)
    save(OUT/'spectral.csv',spectral)
