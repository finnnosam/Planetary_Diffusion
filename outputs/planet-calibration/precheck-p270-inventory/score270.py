"""Matched Earth fits, layer densities and balances for the prescribed runs."""
from inventory270 import CODES, np, file, OUT, save, read, BANDS, R, UNIT, mf, sys
from base269 import Study, D, rms, prod

CASES = ('add-32-52','exchange-32-52','add-32-104','exchange-32-104','add-48-52','exchange-48-52')
USE = (D>=2)&(D<=8)
I = mf.alm_index(2,2,31)


def audit(path,code):
    log = read(path.with_suffix('.csv'))
    def col(k):
        return np.array([float(r[k]) for r in log])
    np.testing.assert_array_equal(col('ma'),np.arange(499,-1,-1))
    np.testing.assert_allclose(col('absorbed')+col('emitted'),15.,rtol=1.e-10)
    np.testing.assert_allclose(col('lost')+col('retained'),col('vol'),rtol=1.e-10)
    # Independent first-release ledger from the older marker integration.
    from area267 import OUT as archive
    old = read(archive/'exchange'/f'{code}-volume.csv')
    released = np.array([float(r['added']) for r in old])
    np.testing.assert_array_equal(col('ma'),[float(r['age']) for r in old])
    release_error = np.max(abs(np.diff(col('vol'),prepend=0.)-released))/released.max()
    assert release_error<1.e-10
    np.testing.assert_allclose(col('thermal')+col('export')+15*UNIT*(500-col('ma')),
                               col('supplied'),rtol=1.e-10,atol=1.e-10*UNIT)
    if 'exchange' in path.name:
        np.testing.assert_allclose(col('displaced'),col('vol'),rtol=1.e-10)
        assert col('peak').max()<=1+1.e-10
    assert max(col('error').max(),col('defect').max())<1.e-10
    with np.load(path) as a:
        rock,cold,hot,r = (a[k] for k in ('rock','cold','hot','faces'))
        n = rock.shape[1]
        area = -np.diff(np.cos(np.linspace(0,np.pi,n+1)))[:,None]*np.pi/n
        v = -np.diff(r**3)[:,None,None]*area/3.
        np.testing.assert_allclose([(rock*v).sum(),((cold-hot)*v).sum()],
                                   [col('retained')[-1],col('thermal')[-1]],rtol=1.e-10)
    return dict(peak=col('peak').max(),peakNow=rock.max(),base=rock[-1].max(),
                hot=(hot*v).sum()/UNIT,cold=(cold*v).sum()/UNIT,wall=col('wall').max(),
                absorbed=col('absorbed').mean(),emitted=col('emitted').mean(),
                released=col('vol')[-1],exited=col('lost')[-1],
                error=col('error').max(),defect=col('defect').max(),releaseError=release_error)


def main(cases):
    s = Study()
    depth = s.g.z/1000
    scores,layers,checks,swaps = [],[],[],[]
    def compare(code,case,x):
        meta = dict(code=code,case=case)
        scores.append(dict(**meta,**s.score(x)))
        print(code,case,*(round(v,4) for v in s.score(x).values()),flush=True)
        for lo,hi in BANDS:
            take = (depth>=lo)&(depth<hi)
            def density(a):
                return a[take].sum(0)*USE/((hi-lo)*1000)
            r = density(x)
            row = dict(**meta,lo=lo,rms=rms(r),real=r[I].real,imag=r[I].imag)
            for name,y in s.obs.items():
                b = density(y)
                row[name+'_error'] = rms(r-b)
                row[name+'_corr'] = prod(r,b)/(rms(r)*rms(b))
            layers.append(row)
        if case=='seismic':
            return
        for name,y in s.obs.items():
            for lo,hi in BANDS+[(1700,2891)]:
                mask = ((depth>=lo)&(depth<hi))[:,None]&USE
                result = s.score(np.where(mask,y,x))
                swaps.append(dict(**meta,model=name,lo=lo,hi=hi,**result))
    for label,y in s.obs.items():
        compare(label,'seismic',y)
    for case in ('coupled',*cases):
        for code in CODES:
            path = file(code,case) if case=='coupled' else OUT/f'{code}-{case}.npz'
            if case!='coupled':
                checks.append(dict(code=code,case=case,**audit(path,code)))
            with np.load(path) as f:
                series = f['x']
            assert len(series)==100 and np.isfinite(series).all()
            if code==CODES[0]:
                prefix = series[50:]
            else:
                np.testing.assert_array_equal(prefix,series[50:])
            compare(code,case,series[0])
    for key,rows in [('scores',scores),('layers',layers),('checks',checks),('swaps',swaps)]:
        save(OUT/(key+'.csv'),rows)


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
