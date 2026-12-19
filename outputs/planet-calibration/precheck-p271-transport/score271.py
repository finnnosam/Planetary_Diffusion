"""Matched gravity, heat, seismic and source checks. One row per independent run."""
from base271 import OUT,LAST,read,save,np,CODES,UNIT,sys,file
from base269 import Study,rms,prod
from score270 import BANDS,USE,I

ARMS = [('control',32),('control',48),('control',56),
        ('basal',32),('basal',48),('limited',32),('limited',48),
        ('reservoir',32),('once',48),('twice',32),('twice',48)]
FIXED = [(0,271),(32,52),(32,104),(48,52)]


def assess(study,code,case,n,x,rows,layers):
    assert np.isfinite(x).all()
    head = dict(code=code,case=case,n=n)
    result = study.score(x)
    passed = (min(result['chambat'],result['nakiboglu'])>=.5 and result['flow']>0 and
              all(150<=result[k]<=300 for k in ('long','whole')))
    rows.append(dict(**head,**result,passed=passed))
    depth = study.g.z/1000
    for lo,hi in BANDS:
        j = (depth>=lo)&(depth<hi)
        def column(a):
            return a[j].sum(0)*USE/((hi-lo)*1000)
        u = column(x)
        stats = dict(**head,lo=lo,rms=rms(u),real=u[I].real,imag=u[I].imag)
        for model,y in study.obs.items():
            a = column(y)
            stats[model] = rms(a-u)
            stats[model+'Corr'] = prod(a,u)/rms(a)/rms(u)
        layers.append(stats)


def history(code,case,n):
    if case=='control' and n!=56:
        return LAST/f'{code}-exchange-{n}-52.npz'
    return OUT/f'{code}-{case}-{n}.npz'


def main(partial=False):
    s = Study()
    rows,layers,ledgers,pulses,terms,heat = [],[],[],[],[],[]
    for model,x in s.obs.items():
        assess(s,model,'seismic',0,x,rows,layers)
    for code in CODES:
        with np.load(file(code,'coupled')) as f:
            assess(s,code,'marker',0,f['x'][0],rows,layers)
    for case,n in ARMS:
        pair = [history(code,case,n) for code in CODES]
        if partial and not all(p.is_file() for p in pair):
            continue
        for code,path in zip(CODES,pair):
            log = read(path.with_suffix('.csv'))
            def col(k):
                return np.array([float(r[k]) for r in log])
            with np.load(path) as f:
                x = f['x']
                chem = f['chem'] if 'chem' in f else None
            start = 500+250*{'once':1,'twice':2}.get(case,0)
            np.testing.assert_array_equal(col('ma'),np.arange(start-1,-1,-1))
            assert x.shape==(start//5,59,528)
            if code==CODES[0]:
                prefix = x[50:]
            else:
                np.testing.assert_array_equal(prefix,x[50:])
            np.testing.assert_allclose(col('absorbed')+col('emitted'),15.,rtol=1.e-10)
            np.testing.assert_allclose(col('thermal')+col('export')+15*UNIT*(start-col('ma')),
                    col('supplied'),rtol=1.e-10,atol=UNIT*1.e-10)
            err = max(col('error').max(),col('defect').max())
            chemical = 'combined' in log[0]
            peak = col('combined' if chemical else 'peak').max()
            assert err<1.e-10 and peak<=1+1.e-10
            if 'rock' in log[0]:
                np.testing.assert_allclose(col('rock')+col('lost'),col('added'),rtol=1.e-10)
            if chemical:
                np.testing.assert_allclose(col('remaining')+col('exported'),1.,rtol=1.e-10)
                assess(s,code,case+'Thermal',n,x[0]-chem,rows,layers)
                terms.append(dict(code=code,case=case,n=n,remaining=col('remaining')[-1],
                            below=col('bottom')[-1],gravity=rms(s.g.k.geoid(chem)),
                            flow=s.score(x[0])['flow']-s.score(x[0]-chem)['flow']))
            if start>500:
                # All runs start from the same zero state with the same forcing block.
                with np.load(history(code,'control',n)) as f:
                    np.testing.assert_array_equal(x[-50:],f['x'][50:])
            assess(s,code,case,n,x[0],rows,layers)
            ledgers.append(dict(code=code,case=case,n=n,peak=peak,error=err,
                wall=col('wall').max(),absorbed=col('absorbed')[-500:].mean(),
                startThermal=col('thermal')[-501]/UNIT if start>500 else 0.,
                startWarm=col('warm')[-501] if start>500 else 0.,
                finalThermal=col('thermal')[-1]/UNIT))
    for code in CODES:
        reference = None
        for n,nz in FIXED:
            key = OUT/f'{code}-fixed-{n}-{nz}'
            if partial and not key.with_suffix('.npy').is_file():
                continue
            table = read(key.with_suffix('.csv'))
            assert len(table)==100
            col = lambda k:np.array([float(r[k]) for r in table])
            if reference is None:
                reference = col('injected'),col('tagged')
            np.testing.assert_allclose([col('injected'),col('tagged')],reference,rtol=1.e-12)
            np.testing.assert_allclose(col('warm')+col('hotout')+col('absorbed'),
                                       (500-col('ma'))*15.,rtol=1.e-10)
            current = np.array([col(k)[-1] for k in ('warm','absorbed','hotout')])
            if n==0:
                marker = current
            if not partial:
                delta,absorption,export = current-marker
                np.testing.assert_allclose(delta,-absorption-export,atol=1.e-7)
                heat.append(dict(code=code,n=n,nz=nz,warm=current[0],absorbed=current[1],
                                 exported=current[2],delta=delta,fromContact=-absorption,
                                 fromExport=-export,peakError=col('error').max()))
            assert col('error').max()<1.e-10
            x = np.load(key.with_suffix('.npy'))
            assess(s,code,'fixed'+str(nz),n,x,rows,layers)
            for row in table:
                if int(row['ma']) in (75,50,25,10,0):
                    pulses.append(dict(code=code,n=n,nz=nz,**row))
    for key,v in [('scores',rows),('layers',layers),('balance',ledgers),('pulses',pulses),
                  ('terms',terms),('heat',heat)]:
        if v:
            save(OUT/(key+'.csv'),v)
    for r in rows:
        if 'Thermal' not in r['case']:
            print(r['case'],r['code'],r['n'],*(round(r[k],4) for k in ('chambat','nakiboglu','whole','long','flow')))


if __name__=='__main__':
    main('--partial' in sys.argv)
