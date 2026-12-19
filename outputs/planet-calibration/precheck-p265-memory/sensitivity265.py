"""Tests of the 1700 km result with original seismic radii and harmonic powers."""
from audit265 import Audit,CODES,STARTS,file,np,J,OUT,save,metrics
from pulse264 import D,W,Compare,FACTOR
from common263 import native
from score264 import NORM


def original(c,x,key):
    z,edges,y = native(key)
    share = np.maximum(0,edges[1:]-np.maximum(1700.,edges[:-1]))/np.diff(edges)
    take = (c.g.z>=1700.e3)[:,None]&((D>=2)&(D<=8))
    v = c.expand(c.g.z/1.e3,np.where(take,0.,x))
    v += c.expand(z,share[:,None]*y*((D>=2)&(D<=8)))
    n = c.k.geoid(v)
    a = metrics(n,c.k.surface(v)[0]/3300.)
    return dict(chambat=a['chambat_VR'],nakiboglu=a['nakiboglu_VR'],long=a['long_m'],whole=a['rms'],
                zonal=n[J].real/NORM,flow=FACTOR*c.op.coefficients(v)[c.at,1,J].real)


def tests(g,x,y):
    long = (D>=2)&(D<=8)
    deep = (g.z>=1700.e3)[:,None]
    yield 'common',np.where(deep&long,y,x)
    for cut in [1650,1750]:
        yield str(cut),np.where((g.z>=cut*1000)[:,None]&long,y,x)
    yield 'two',np.where(deep&(D==2),y,x)
    yield 'higher',np.where(deep&(D>2)&(D<=8),y,x)
    amplitude,pattern = x.copy(),x.copy()
    for l in range(2,9):
        mask = D==l
        def power(b):
            return np.sqrt((abs(b[:,mask])**2)@W[mask])
        a,b = power(x),power(y)
        assert np.all(a>0) and np.all(b>0)
        amplitude[:,mask] *= (b/a)[:,None]
        pattern[:,mask] = y[:,mask]*(a/b)[:,None]
        np.testing.assert_allclose(power(amplitude),b,rtol=1.e-10)
        np.testing.assert_allclose(power(pattern),a,rtol=1.e-10)
    yield 'amplitude',np.where(deep,amplitude,x)
    yield 'pattern',np.where(deep,pattern,x)


def main():
    a = Audit()
    c = Compare()
    rows = []
    for start in STARTS:
        for code in CODES:
            with np.load(file(code,start)) as f:
                x = f['x'][0]
            for key,y in a.obs.items():
                meta = dict(start=start,code=code,model=key)
                rows.append(dict(**meta,test='native',**original(c,x,key)))
                for test,v in tests(a.g,x,y):
                    rows.append(dict(**meta,test=test,**a.score(v)))
    save(OUT/'sensitivity.csv',rows)


if __name__=='__main__':
    main()
