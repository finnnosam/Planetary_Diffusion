"""Test concentrations at the resolved angular scales and follow the same parent IDs."""
from inventory270 import (CODES, file, load, np, OUT, save, mf, THICK, RHO, shell, BANDS,
                          Healpix_Base, weights)
from volume267 import angular, D
from identity268 import identity
from score267 import name

GRID = Healpix_Base(32, 'RING')
POINTS = GRID.pix2vec(np.arange(GRID.npix()))
LOC = mf.fields.node_loc(POINTS)
FILTER = angular()[D]
LAYERS = BANDS+[(2800,2891)]


def average(p, w, vol):
    x = mf.point_alm(p,w*(4*np.pi/vol),31)*FILTER
    return mf._synthesis(x,31,LOC,1)


def coords(p):
    return np.rad2deg([np.arctan2(p[1],p[0]),np.arcsin(p[2])])


def track(code,d,a,v,path,case,rows,origins,history):
    if case=='coupled':
        tr = np.load(path.parent/(code+'-all.npy'),mmap_mode='r')
        np.testing.assert_array_equal(np.isfinite(tr[0,:,3]).sum(),len(v['ids']))
        np.testing.assert_array_equal(tr[0,v['ids'],3],v['z'].astype('f4'))
        labels = identity(d)
    else:
        tr = [None]
    for age,snap in enumerate(tr):
        if age==0:
            ids,p,z,live = (v[k] for k in ('ids','pos','z','live'))
        else:
            ids = np.flatnonzero(snap[:,3]>=1700.e3)
            p = snap[ids,:3].astype(float)
            z,live = snap[ids,3:].astype(float).T
        for lo,hi in LAYERS:
            take = (z>=1000*lo)&(z<1000*hi)
            if not take.any():
                continue
            b = ids[take]
            u = p[take]
            vol = shell(lo,hi)
            rock,heat,_ = weights(z[take],d['mass'][b]*live[take],a[b])
            occ = average(u,rock,vol)
            temp = average(u,heat,vol)
            k = occ.argmax()
            lon,lat = coords(POINTS[k])
            hot = np.zeros_like(occ)
            if age==0:
                use = (v['hz']>=1000*lo)&(v['hz']<1000*hi)
                hot = average(v['hp'][use],weights(v['hz'][use],v['hm'][use]),vol)
            rows.append(dict(code=code,case=case,ma=age*10,lo=lo,mean=rock.sum()/vol,
                        peak=occ[k],lon=lon,lat=lat,over=(occ>1).mean(),maxK=temp.max(),
                        atPeakK=temp[k],peakWithHot=(occ+hot/1500).max() if age==0 else ''))
            if age==0:
                print(rows[-1],flush=True)
            if case!='coupled' or age>0:
                continue
            # Direct evaluation at the peak, without any harmonic interpolation.
            poly = (2*np.arange(16)+1)
            def factor(xyz):
                return np.polynomial.legendre.legval(xyz@POINTS[k],poly)**2/256
            value = rock*factor(u)/vol
            np.testing.assert_allclose(value.sum(),occ[k],atol=1.e-8)
            group,inv = np.unique(np.column_stack([labels[0][b],labels[1][b],d['burial'][b]//50]),
                                  axis=0,return_inverse=True)
            parts = np.bincount(inv,value)
            for index in parts.argsort()[::-1][:8]:
                i,j,t = group[index].astype(int)
                kept = np.flatnonzero(inv==index)
                sample = b[kept[value[kept].argmax()]]
                x,y = coords(d['pos'][sample])
                origins.append(dict(code=code,lo=lo,donor=i,host=j,start=t*50,portion=parts[index],
                    neff=occ[k]**2/(value@value),id=sample,burial=d['burial'][sample],lon=x,lat=y))
            for step,old in enumerate(tr[:11]):
                ix = np.flatnonzero((old[:,3]>=lo*1000)&(old[:,3]<hi*1000))
                r = THICK*RHO*a[ix]/mf.prem_lower_mantle_density(old[ix,3].astype(float)/1000)
                h = factor(old[ix,:3].astype(float))*r/vol
                history.append(dict(code=code,lo=lo,ma=step*10,peak=h.sum(),
                                    same=h[np.isin(ix,b)].sum()))


if __name__=='__main__':
    rows,origins,history = [],[],[]
    for code in CODES:
        for case in ('exchange','smooth','coupled'):
            path = name(code,case) if case!='coupled' else file(code,case)
            d,a,v = load(code,path)
            track(code,d,a,v,path,case,rows,origins,history)
    for tag,table in [('resolved',rows),('origins',origins),('history',history)]:
        save(OUT/(tag+'.csv'),table)
