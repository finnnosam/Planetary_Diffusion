"""Track the live velocity and gravity separately from weights on present survivors."""
from common263 import Compare,OUT,KEYS,CODES,mf,np,save,path
from score262 import DATA
from zonal263 import I,NORM


def main():
    c = Compare()
    rows = []
    with np.load(DATA/'historical_geoid/geoid.npz') as f:
        np.testing.assert_array_equal(f['age_ma'],np.arange(0,251,5))
        m = {k:[mf.spectrum(v,31)[2]**.5 for v in f[k]] for k in ('geoid','geoid_nolvv')}
    for key in KEYS:
        if key in CODES:
            with np.load(path(key)) as f:
                series = [c.expand(c.data[key][0],v) for v in f['x']]
        else:
            series = [c.load(key)]
        for i,x in enumerate(series):
            n = c.k.geoid(x)
            row = dict(key=key,age=5*i,degree2=mf.spectrum(n,31)[2]**.5,zonal=n[I].real/NORM,
                       mf0=m['geoid'][i],alt=m['geoid_nolvv'][i])
            bands = np.searchsorted([660,1700,2500],c.z,side='right')
            for j,name in enumerate(('upper','middle','deep','base','total')):
                a = x if j==4 else x*(bands==j)[:,None]
                b = c.op.coefficients(a)[c.at,1,I]
                # Southward at 45 N equals equatorward at both +/-45.
                row[name] = -1.e3*1.5*np.sqrt(5)*b.real/NORM
            np.testing.assert_allclose(row['total'],sum(row[k] for k in ('upper','middle','deep','base')),atol=1.e-8)
            rows.append(row)
    save(OUT/'history.csv',rows)


if __name__=='__main__':
    main()
