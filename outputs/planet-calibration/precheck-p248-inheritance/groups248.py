"""Score deep contributions with and without displacement since the 660 km crossing."""
import numpy as np
from trace248 import IND,ORDER,SCALE,COEF,DEG,expand
from replay248 import L,mf,path,OUT,SOURCES,rms,prod,save,data,history,places,kernels
from compare248 import load,metrics,references
from compare247 import band


def dataset(name,case):
    d = data(name)
    if case=='aligned':
        old = history(500)
        d = {k:np.concatenate([d[k],old[k]]) for k in old if k in d}
    with np.load(path(name,case)/'trace.npz') as f:
        d.update({'deep':f['mass'],**{k:f[k] for k in ('actual','entry','radial','xyz')}})
    return d


def continuous(d):
    # Evaluate only the two degrees needed at the exact point, without
    # spreading each individual trench sample across the transport grid.
    total = np.zeros(len(L),complex)
    for i,l in enumerate(DEG):
        a = mf.point_alm(d['cross'],d['radial'][:,i],31)
        total[L==l] = a[L==l]
    return total


def scores(d,refs):
    a = expand(d['actual'].sum(0))
    b = expand(d['entry'].sum(0))
    out = {}
    for model,kind,o in refs:
        if kind!='signed':
            continue
        for l in DEG:
            # Pack the dot product with the geoid residual in the same
            # real orthonormal basis as the per-event columns.
            w = ((2*o-a-b)[ORDER]/SCALE).real*(COEF==l)/(4*np.pi*prod(o,o,l,l))
            x = (d['actual']-d['entry'])@w
            np.testing.assert_allclose(x.sum(),(rms(b-o,l,l)**2-rms(a-o,l,l)**2)/prod(o,o,l,l),atol=1.e-9)
            out[f'{model}_{l}'] = x
            # Integrate the correlation gradient between the two fields.
            # Each group receives only the effect of its own displacement.
            u,w = np.polynomial.legendre.leggauss(48)
            grad = np.zeros_like(o)
            for s,weight in zip((u+1)/2,w/2):
                n = b+s*(a-b)
                v = rms(n,l,l)
                grad += weight*(o-n*prod(o,n,l,l)/v**2)/(v*rms(o,l,l))
            v = (grad[ORDER]/SCALE).real*(COEF==l)/(4*np.pi)
            y = (d['actual']-d['entry'])@v
            np.testing.assert_allclose(y.sum(),metrics(a,o,l,l)['corr']-metrics(b,o,l,l)['corr'],atol=1.e-8)
            out[f'{model}_pattern{l}'] = y
    return out


def groups(d,keys):
    order = np.lexsort(keys[::-1])
    changed = np.any(np.diff(np.stack(keys)[:,order],axis=1)!=0,axis=0)
    for j in np.split(order,1+np.flatnonzero(changed)):
        yield j


def centroid(x):
    u = x/np.linalg.norm(x)
    return np.degrees(np.arctan2(u[1],u[0])),np.degrees(np.arcsin(u[2].clip(-1,1)))


def groupinfo(d,j,values):
    w = d['deep'][j]
    def avg(a):
        return np.average(a,weights=w)
    start = w@d['cross'][j]
    end = d['xyz'][j].sum(0)
    lon,lat = centroid(start)
    x,y = centroid(end)
    return dict(n=len(j),buried=d['mass'][j].sum(),deep=w.sum(),age=avg(d['age'][j]),
                burial=avg(d['burial'][j]),speed=avg(d['speed'][j])*1.e3,
                lon=lon,lat=lat,final_lon=x,final_lat=y,dlon=(x-lon+180)%360-180,
                concentration=np.linalg.norm(end)/w.sum(),
                **{k:v[j].sum() for k,v in values.items()})


def main():
    totals,pairs,dates = [],[],[]
    refs = list(references())
    for name in SOURCES:
        for case in ('empty','aligned'):
            if not (path(name,case)/'trace.npz').exists():
                continue
            d = dataset(name,case)
            key = dict(source=name,case=case)
            actual = expand(d['actual'].sum(0))
            if case=='aligned':
                f = load(path(name,case))
                older = d['burial']>=250
                forward = band(kernels('sh08',tuple(f['r']))[1],f['inherited'],1700,2500)
                back = expand(d['actual'][older].sum(0))
                np.testing.assert_allclose(back[IND],forward[IND],atol=1.e-8)
            entry = expand(d['entry'].sum(0))
            exact = continuous(d)
            for model,kind,o in refs:
                for l in DEG:
                    for label,n in [('actual',actual),('entry',entry),('exact',exact)]:
                        totals.append(dict(**key,model=model,kind=kind,degree=l,where=label,
                                           **metrics(n,o,l,l),**places(n*(L==l))))
            values = scores(d,refs)
            bins = (d['burial']//25).astype(int)*25
            for j in groups(d,[bins]):
                dates.append(dict(**key,t=bins[j[0]],**groupinfo(d,j,values)))
            for j in groups(d,[bins,d['donor'],d['host']]):
                if not d['deep'][j].sum():
                    continue
                i = j[0]
                pairs.append(dict(**key,t=bins[i],down=d['donor'][i],over=d['host'][i],
                                  **groupinfo(d,j,values)))
    for file,rows in [('comparison',totals),('pairs',pairs),('dates',dates)]:
        save(OUT/(file+'.csv'),rows)


if __name__=='__main__':
    main()
