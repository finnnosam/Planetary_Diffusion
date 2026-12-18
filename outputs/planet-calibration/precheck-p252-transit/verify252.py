"""Summarize annual face budgets and first passage against matched admissions."""
import numpy as np
from boundary252 import OUT, read, save


def budgets(dest):
    a = np.genfromtxt(dest/'budget.csv',delimiter=',',names=True)
    assert len(a)==750
    for k in range(3):
        for stop in [250,92]:
            b = a[(a['band']==k)&(a['t']<stop)]
            values = {key:b[key].sum() for key in b.dtype.names[6:-2]}
            delta = b['final'][-1]-b['initial'][0]
            yield dict(name=dest.name,band=k,start=stop,delta=delta,**values,
                       volume=b['volume'].max(),thermal=b['thermal'].max())


def passage(dest):
    a = np.genfromtxt(dest/'passage.csv',delimiter=',',names=True)
    total = float(read(dest/'steps.csv')[-1]['admitted'])
    assert len(a)==1000
    for face in np.unique(a['face']):
        b = a[a['face']==face]
        global_down = b[b['local']==0][-1]['down']/total
        local = b[b['local']==1][-1]
        outside = 1.-local['paid']/total
        assert abs(outside)<1.e-10
        assert global_down>=local['down']/total-1.e-10
        yield dict(name=dest.name,face=face,global_down=global_down,outside=outside,
                   **{k:local[k]/total for k in ['down','side','top','left']},error=b['error'].max())


def tables():
    dirs = sorted(p.parent for p in OUT.glob('*/passage.csv'))
    for key,func in [('budgets',budgets),('first',passage)]:
        rows = [r for d in dirs for r in func(d)]
        save(OUT/(key+'.csv'),rows)
    return dirs


def verify():
    names = {f'{c}-{m}-{d}-{p}' for c in ['EEE','LLL','whole','local']
             for m in ['partial','transient','open','phase']
             for d,p in ([(8,1)] if c=='local' else [(8,1),(8,2),(12,1)])}
    names.update(f'{c}-{m}-8-1' for c in ['EEE','LLL','whole'] for m in ['linear','broad'])
    names.update(f'{c}-spread-8-1' for c in ['EEE','LLL','whole','local'])
    summaries = read(OUT/'summary.csv')
    assert names=={r['name'] for r in summaries}=={r['name'] for r in read(OUT/'results.csv')}
    assert len(read(OUT/'profiles.csv'))==8*(len(names)+2)
    assert len(read(OUT/'seismic.csv'))==24*len(names)
    tracers,sources = {},{}
    for r in summaries:
        assert max(float(r[k]) for k in ('thermal','tracer','volume'))<1.e-10
        code = r['code']
        dest = OUT/r['name']
        cohort = 'local' if code=='local' else 'fixed'
        history = [(float(v['t']),float(v['admitted'])) for v in read(dest/'steps.csv')]
        np.testing.assert_allclose(history,tracers.setdefault(cohort,history),rtol=1.e-12)
        supply = [(float(v['paid']),float(v['area'])) for v in read(dest/'checks.csv')]
        np.testing.assert_allclose(supply,sources.setdefault(code,supply),rtol=1.e-12)
        if r['mode'] in ('phase','linear','broad','spread'):
            a = np.genfromtxt(dest/'temperature.csv',delimiter=',',names=True)
            assert len(a)==250*int(r['parts'])+1 and np.all(np.diff(a['t'])<0)
            assert a['mean_m'].max()<=0.
            if r['mode']=='spread':
                print(dest.name,a['max_K'].max(),a['moved'].max())
                assert a['max_K'].max()<1950. and 0.<a['moved'].max()<1.
            if r['mode']!='linear':
                assert a['min_m'].min()>-8145.
    dirs = tables()
    assert {d.name for d in dirs}=={f'{c}-{m}-8-1' for c in ('EEE','LLL','whole')
                                    for m in ('partial','phase','open')}
    for key in ['first','budgets']:
        fields = ['error'] if key=='first' else ['volume','thermal']
        error = max(float(r[k]) for r in read(OUT/(key+'.csv')) for k in fields)
        print(key,error)
        assert error<1.e-10
    print('verified',len(names),'replays and',len(dirs),'audits')


if __name__=='__main__':
    verify()
