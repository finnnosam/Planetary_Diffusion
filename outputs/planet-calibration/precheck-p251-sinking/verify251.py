"""Check paired histories, identify divergence and aggregate the signed sources."""
from itertools import product,combinations
import numpy as np
from run251 import OUT, directory, read, save, BEFORE, PAIRS, select
from vertical251 import LABELS
from supply251 import archive


def cases():
    main = [''.join(k) for k in product('EL',repeat=3)]
    for code in main:
        yield code,'both',8
        if code[0]==code[1]:
            yield code,'original',8
            yield code,'both',12
    for code in ('LEEEE','ELEEE','EELEE','ELLLL','LELLL','LLELL','Lmatched','Ematched',
                 'Learlier','Eearlier','outside','whole','qualified'):
        yield code,'both',8
        if code in ('Eearlier','outside','whole','qualified'):
            yield code,'both',12


def check_cases():
    expected = {directory(*p).name for p in cases()}
    for table,n in [('summary',1),('results',1),('seismic',24)]:
        rows = read(OUT/(table+'.csv'))
        keys = [directory(a['code'],a['mode'],a['degree']).name for a in rows]
        assert set(keys)==expected and all(keys.count(k)==n for k in expected)
    summaries = read(OUT/'summary.csv')
    profiles = read(OUT/'profiles.csv')
    for name in expected|{'smean2','s40rts'}:
        for region in ('sector','interior'):
            p = [a for a in profiles if a['name']==name and a['region']==region]
            assert len(p)==4 and all(float(a['kg_m2'])>=0 for a in p)
            assert abs(sum(float(a['fraction']) for a in p)-1.)<1.e-10
    assert max(float(a[k]) for a in summaries for k in ('thermal','tracer','volume'))<1.e-10
    # All variations carry precisely the same dated trench mass, even
    # when their surrounding supply or transfer times differ.
    np.testing.assert_allclose([float(a['admitted']) for a in summaries],float(summaries[0]['admitted']),rtol=1.e-12)
    for mode,degree in [('both',8),('both',12),('original',8)]:
        ref = None
        for code,m,l in cases():
            if (m,l)!=(mode,degree):
                continue
            path = directory(code,m,l)
            step = read(path/'steps.csv')
            schedule = np.array([[float(a['t']),float(a['admitted'])] for a in step])
            if ref is None:
                ref = schedule
            np.testing.assert_array_equal(schedule,ref)
            if code=='EEE':
                with np.load(path/'final.npz') as v, np.load(BEFORE/f'repaired-{mode}-48-{degree}'/'final.npz') as prior:
                    np.testing.assert_array_equal(v['x'],prior['x'])
    with np.load(OUT/'inferred.npz') as a, np.load(OUT/'earlier.npz') as b:
        d = archive()
        assert len(np.unique(a['index']))==len(a['index'])
        assert (d['speed'][a['index']]>0).all()
        assert np.isfinite(a['age']).all() and (a['age']>=a['lag']).all()
        assert np.isin(a['offset'],[1,2,3]).all() and np.isin(a['lag'],range(1,6)).all()
        assert (d['burial'][a['index']]+a['lag']<=250).all()
        assert not np.isfinite(d['age'][a['index']]).any()
        take = a['index']
        j = select(d,PAIRS[0])&(d['burial']>=100)&(d['burial']<125)
        np.testing.assert_array_equal(d['pos'][take[j[take]]],b['pos'])
        np.testing.assert_allclose(a['age'][j[take]],b['age'],rtol=1.e-10)
    print(len(expected),'histories verified')


def effects():
    rows = read(OUT/'summary.csv')
    base = {a['code']:a for a in rows if a['mode']=='both' and a['degree']=='8' and len(a['code'])==3}
    names = ['Farallon','other_old','recent']
    effects = []
    for n in range(1,4):
        for subset in combinations(range(3),n):
            values = []
            for code in base:
                if any(code[k]=='L' for k in subset):
                    continue
                pairs = [(name,(-1)**sum(name[k]=='E' for k in subset)) for name in base
                         if all(code[k]==name[k] or k in subset for k in range(3))]
                values.append(sum(s*float(base[c]['depth']) for c,s in pairs))
            effects.append(dict(factor='+'.join(names[k] for k in subset),low=min(values),high=max(values),
                                mean=np.mean(values),absolute=np.mean(np.abs(values))))
    save(OUT/'effects.csv',effects)
    for a in effects:
        print(a['factor'],round(a['mean'],2),round(a['low'],2),round(a['high'],2))


def budget():
    totals = []
    for path in sorted(OUT.glob('*/vertical.csv')):
        rows = read(path)
        last = rows[-1]
        assert max(abs(float(a['error'])) for a in rows)<.001
        def total(k):
            return sum(float(a.get(k,0.)) for a in rows)
        parts = {k:total(k+'_direct')+total(k+'_stress') for k in LABELS}
        direct,stress = [sum(total(k+'_'+s) for k in LABELS) for s in ('direct','stress')]
        q = {k:total(k) for k in ('degree1_2','degree3_4','degree5_8','degree9_12')}
        adv = total('adv')
        rtn = total('return_flow')
        assert abs(adv-sum(parts.values())-rtn)<.001
        assert abs(adv-sum(q.values())-rtn)<.001
        totals.append(dict(name=path.parent.name,net=last['delta'],adv=adv,diff=total('diff'),
                           exit_term=last['exit_term'],direct=direct,stress=stress,**parts,
                           return_flow=rtn,**q))
    assert len(totals)==8
    save(OUT/'components.csv',totals)


def divergence():
    rows = []
    for mode,degree in [('both',8),('both',12),('original',8)]:
        for left,right in [('LLL','EEE'),('LLE','EEE'),('LLL','EEL'),('Eearlier','EEE')]:
            if mode=='original' and left=='Eearlier':
                continue
            a,b = [read(directory(code,mode,degree)/'steps.csv') for code in (left,right)]
            gap = np.array([float(x['depth'])-float(y['depth']) for x,y in zip(a,b,strict=True)])
            above = np.minimum.accumulate(gap[::-1])[::-1]>(2891-300)/52
            i = np.flatnonzero(above)[0]
            rows.append(dict(mode=mode,degree=degree,left=left,right=right,t=a[i]['t'],gap=gap[i],
                             lon=a[i]['lon'],lat=a[i]['lat'],depth=a[i]['depth'],other=b[i]['depth']))
    save(OUT/'divergence.csv',rows)


if __name__=='__main__':
    check_cases()
    effects()
    divergence()
    budget()
