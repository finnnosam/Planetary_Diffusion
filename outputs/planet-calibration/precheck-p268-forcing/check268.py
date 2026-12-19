"""Check temporal controls, trace budgets and independent regional decompositions."""
from history268 import OUT,LAST,CASES,CODES,np,read,save,Smooth
from split268 import split
from influence268 import test
from local268 import midpoint


def exercise():
    test()
    g = Smooth()
    rng = np.random.default_rng(268)
    p = rng.normal(size=(1200,3))
    p /= np.linalg.norm(p,axis=1)[:,None]
    z = rng.uniform(320.e3,2880.e3,len(p))
    m = rng.normal(size=len(p))*1.e18
    active = np.arange(len(p))%3!=0
    step = np.ones(active.sum())
    x = g.loads(p,z,m)
    def reload(a,b):
        u,v = p.copy(),z.copy()
        u[active],v[active] = a,b
        return g.loads(u,v,m)
    for mode in ('path','refresh','coupled'):
        q,h = split(mode)(g,x,p[active],z[active],step,reload)
        a,b = p.copy(),z.copy()
        if mode=='coupled':
            midpoint(g,a,b,m,active,1.)
        else:
            for j in range(2):
                y = g.loads(a,b,m) if mode=='refresh' else x
                a[active],b[active] = g.advect(y,a[active],b[active],step*.5)
        np.testing.assert_allclose(h,b[active],rtol=0.,atol=1.e-6)
        np.testing.assert_allclose(q,a[active],rtol=0.,atol=1.e-12)
        np.testing.assert_allclose(np.linalg.norm(q,axis=1),1.,atol=1.e-12)
        # A marker released partway through the second half moves only once.
        dt = step*.25
        if mode!='coupled':
            q,h = split(mode)(g,x,p[active],z[active],dt,reload)
            a,b = g.advect(x,p[active],z[active],dt)
            np.testing.assert_array_equal(h,b)
            np.testing.assert_array_equal(q,a)
    print('forward/transpose, frozen paths, refreshed loads and coupled step passed')


def pick(rows,**kw):
    return [r for r in rows if all(r[k]==str(v) for k,v in kw.items())]


def sumcol(rows,k):
    return sum(float(r[k]) for r in rows)


def check(cases):
    scores,burial,pairs,origin,regions,currents = [read(OUT/(s+'.csv')) for s in
                              ('scores','burial','pairs','origin','regions','currents')]
    controls = read(LAST/'scores.csv')
    archived = read(LAST/'paths.csv')
    paths,source,lat,window = [],[],[],[]
    for code in CODES:
        for case in cases:
            key = dict(code=code,case=case)
            s, = pick(scores,**key)
            if case=='smooth':
                prev, = pick(controls,**key)
                for k in ('chambat','nakiboglu','flow','long','whole'):
                    np.testing.assert_allclose(float(s[k]),float(prev[k]),atol=1.e-8)
            b = pick(burial,**key)
            assert len(b)==11
            for k in ('flow','midflow','midAsia','deepAsia'):
                np.testing.assert_allclose(sumcol(b,k),sumcol(pick(pairs,**key),k),atol=1.e-6)
            for field,band in [('flow','total'),('midflow','middle')]:
                rows = pick(currents,band=band,**key)
                np.testing.assert_allclose(sumcol(b,field),sumcol(rows,'flow'),atol=1.e-6)
            for field,band in [('midAsia','middle'),('deepAsia','deep')]:
                rows = pick(regions,region='asia',band=band,**key)
                np.testing.assert_allclose(sumcol(b,field),sumcol(rows,'density'),atol=1.e-6)
            for group,lo,hi in [('pre250',250,500),('0to50',0,50),('50to250',50,250)]:
                selected = [v for v in b if v['age']!='warm' and lo<=int(v['age'])<hi]
                rows = pick(origin,group=group,**key)
                row, = pick(rows,source='all')
                np.testing.assert_allclose(float(row['now']),sumcol(selected,'midflow'),atol=1.e-6)
                np.testing.assert_allclose(sumcol(rows,'now'),2*float(row['now']),atol=1.e-6)
            def local(table):
                return read(OUT/case/(code+'-'+table+'.csv'))
            group = local('groups')
            source.extend(group)
            for row in local('paths'):
                sel = dict(**key,step=row['step'],region=row['region'])
                if case=='smooth':
                    ref, = pick(archived,**sel)
                    for k,j in [('kg','kg'),('travel','reach'),('base','basal')]:
                        np.testing.assert_allclose(float(row[k]),float(ref[j]),rtol=1.e-8)
                expect = row['older' if case=='smooth' else 'cold']
                np.testing.assert_allclose(sumcol(pick(group,**sel),'km'),float(expect),atol=.01)
                paths.append(row)
            if case not in ('smooth','coupled','half'):
                continue
            lat.extend(local('lat'))
            allforces = local('forcing')
            for step in (10,20):
                summary, = pick(lat,step=step,**key)
                series = pick(local('history'),step=step,**key)
                exact = sum(float(r['change']) for r in series if 200<=int(r['age'])<360)
                def integrate(k):
                    return sum(float(r[k])*(.5 if int(r['age']) in (200,360) else 1.)
                               for r in series if 200<=int(r['age'])<=360)
                mid,hot = integrate('middle'),integrate('hot_middle')
                amount = sumcol(pick(allforces,step=step),'contribution')
                np.testing.assert_allclose(mid,hot+amount+float(summary['unlabelled']),atol=1.e-6)
                row, = pick(origin,group='pre250',source='all',**key)
                np.testing.assert_allclose(float(summary['actual']),float(row['now'])-float(row['entry']),atol=1.e-5)
                window.append(dict(**key,step=step,exact=exact,integral=integrate('predicted'),
                                   middle=mid,hot=hot,labelled=amount))
    for table,rows in [('paths',paths),('groups',source),('latitude',lat),('window',window)]:
        save(OUT/(table+'.csv'),rows)
    print(len(cases)*2,'histories passed. Worst ledger error',max(float(r['error']) for r in scores))


if __name__=='__main__':
    import sys
    exercise()
    check(sys.argv[1:] or CASES)
