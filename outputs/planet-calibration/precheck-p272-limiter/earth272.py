"""Compare present-day simulated density with velocity-derived density and EGM2008."""
from base272 import OUT, LAST, PRIOR, read, save, CODES, np, mf, sys
from base269 import Study, W, prod, rms
from score270 import USE, audit
from audit265 import EDGES

GRIDS = [(32,52),(32,104),(48,52),(56,52)]
BANDS = [(1000,2000),(1700,2500),(2500,2891)]


def region(west,east,south=35,north=55):
    q,w = np.polynomial.legendre.leggauss(12)
    def scale(a,b):
        return (a+b+(b-a)*q)/2
    z,t = np.meshgrid(scale(*np.sin(np.radians([south,north]))),scale(*np.radians([west,east])))
    r = np.sqrt(1-z*z)
    p = np.stack([r*np.cos(t),r*np.sin(t),z],axis=-1).reshape(-1,3)
    return mf.point_alm(p,np.outer(w,w).ravel()/4,31).conj()*W


def main(partial):
    s = Study()
    np.testing.assert_allclose(s.g.z,(EDGES[:-1]+EDGES[1:])*500)
    masks = dict(china=region(100,120),east=region(120,140),line=region(110,110))
    tables = {k:[] for k in ('gravity','bands','profile','ledger','matched')}

    def compare(code,method,n,nz,x):
        meta = dict(code=code,method=method,n=n,nz=nz)
        scores = s.score(x)
        passed = min(scores['chambat'],scores['nakiboglu'])>=.5 and scores['flow']>0 and all(
            150<=scores[k]<=300 for k in ('long','whole'))
        tables['gravity'].append(dict(**meta,**scores,passed=passed))
        print(code,method,n,nz,*(round(v,4) for v in scores.values()))
        def local(a):
            return {k:np.dot(a,b).real for k,b in masks.items()}
        for lo,hi in BANDS:
            take = (s.g.z>=1000*lo)&(s.g.z<1000*hi)
            assert np.isclose(np.diff(EDGES)[take].sum(),hi-lo)
            def column(y):
                return y[take].sum(0)*USE/(1000*(hi-lo))
            a = column(x)
            row = dict(**meta,lo=lo,hi=hi,**local(a),rms=rms(a))
            for key,y in s.obs.items():
                b = column(y)
                row[key+'Error'] = rms(a-b)
                row[key+'Corr'] = prod(a,b)/rms(a)/rms(b)
            tables['bands'].append(row)
        for depth,a,dz in zip(s.g.z/1000,x,np.diff(EDGES)):
            tables['profile'].append(dict(**meta,depth=depth,**local(a*USE/(1000*dz))))

    for key,x in s.obs.items():
        compare(key,'seismic',0,0,x)
    for code in CODES:
        for label,folder,grid in [('marker',PRIOR,'0-271'),('minmod',PRIOR,'48-52'),
                                  ('superbee',OUT/'superbee','48-52')]:
            path = folder/f'{code}-fixed-{grid}.csv'
            if partial and not path.exists():
                continue
            log = read(path)
            def col(key):
                return np.array([float(row[key]) for row in log])
            np.testing.assert_array_equal(col('ma'),np.arange(495,-1,-5))
            np.testing.assert_allclose(col('warm')+col('hotout')+col('absorbed'),15*(500-col('ma')),rtol=1.e-10)
            assert col('error').max()<1.e-10
            if label=='marker':
                source = col('injected'),col('tagged')
            np.testing.assert_allclose([col('injected'),col('tagged')],source,rtol=1.e-12)
            tables['matched'].append(dict(code=code,method=label,worst=col('error').max(),**log[-1]))
    for n,nz in GRIDS:
        for label,folder in [('minmod',LAST),('superbee',OUT/'superbee')]:
            prefix = None
            for code in CODES:
                path = folder/f'{code}-exchange-{n}-{nz}.npz'
                if n==56 and label=='minmod':
                    path = PRIOR/f'{code}-control-56.npz'  # already audited by score271
                elif partial and not path.exists():
                    continue
                else:
                    tables['ledger'].append(dict(code=code,method=label,n=n,nz=nz,**audit(path,code)))
                with np.load(path) as f:
                    x = f['x']
                assert x.shape==(100,59,528) and np.isfinite(x).all()
                if prefix is not None:
                    np.testing.assert_array_equal(prefix,x[50:])
                prefix = x[50:]
                compare(code,label,n,nz,x[0])
    for k,rows in tables.items():
        if rows:
            save(OUT/f'{k}.csv',rows)


if __name__=='__main__':
    main('--partial' in sys.argv)
