"""Separate changes to the force history from changes to the stress response."""
from functools import lru_cache
from pulse264 import OUT,events,read,path,np,prod,rms,Grid,save,J,FACTOR,D,sys
from couple264 import coupled,CASES
from score262 import columns,reference
from budget232 import metrics
from parcels244 import transport
from sites263 import sample

CONTROL = ('original','older','cycle1','cycle2')
MODELS = ('smean2','s40rts')
NORM = np.sqrt(4*np.pi)
GROUPS = dict(iza=92600380,pha=91900701,phu=91900801,far=90200101)


@lru_cache(None)
def model(case):
    if case in CONTROL:
        return Grid()
    return coupled(case)[0]


def field(case,x):
    g = model(case)
    n = g.k.geoid(x)
    h = g.k.surface(x)[0]/3300
    if case in CONTROL:
        v = g.op.coefficients(x)
    else:
        v,q,stats = g.op.evaluate(x)
        n[g.op.s.low] = q['geoid']
        h[g.op.s.low] = q['h']
    flow = FACTOR*v[47:49,1,J].real.mean()
    return n,h,flow


def scores(case,x):
    n,h,flow = field(case,x)
    a = metrics(n,h)
    return dict(chambat=a['chambat_VR'],nakiboglu=a['nakiboglu_VR'],long=a['long_m'],whole=a['rms'],
                zonal=n[J].real/NORM,rms2=rms(n,2,2),flow=flow)


@lru_cache(None)
def ledger(code,old):
    return events(code,old)


def assess(code,case,rows,cross,dated,sites):
    g = model(case)
    old = case in ('older','inherited','balanced','cycle1','cycle2')
    control = 'older' if old else 'original'
    name = path(code).name.replace('-9-1-','-9-2-') if case=='short' else path(code).name
    file = OUT/case/name
    if not file.exists():
        return
    d = ledger(code,old)
    log = read(file.with_suffix('.csv'))
    assert len(log)==(500 if old or case=='short' else 250)
    err = max(float(r['error']) for r in log)
    assert err<1.e-10
    np.testing.assert_allclose([float(r['tw']) for r in log],15.,atol=1.e-9)
    with np.load(file) as f:
        series = f['x']
        x = series[0]
        p,z,ids,live,peak = [f[k] for k in ('pos','z','ids','live','maximum')]
        m = d['mass'][ids]*live
        np.testing.assert_allclose(g.loads(p,z,m)+g.loads(f['hp'],f['hz'],-f['hm']),x,atol=.001,rtol=1.e-7)
    meta = dict(code=code,case=case)
    with np.load(OUT/control/path(code).name) as f:
        orig = f['x'][0]
    for op,source,v in [(control,'new',x),(case,'prior',orig),(case,'new',x),(control,'prior',orig)]:
        cross.append(dict(**meta,operator=op,source=source,**scores(op,v)))
    now = cross[-2]
    for age in (0,25,50,75,100,125,150,175,200):
        n,h,flow = field(case,series[age//5])
        dated.append(dict(**meta,age=age,zonal=n[J].real/NORM,flow=flow,rms2=rms(n,2,2)))
    a = x[(g.z>=1700.e3)&(g.z<2500.e3)].sum(0)
    deep = {key:prod(a,b)/rms(a)/rms(b) for key,b in reference.items()}
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    if case.startswith('cycle'):
        inherited = d['burial'][ids]>=250
        entry[inherited] = np.roll(entry[inherited],int(case[-1]),axis=1)
    gain = g.k.geoid_kernels()[0][2]
    j = g.index(z)
    factor = m*g.factor[j]/g.r[j]**2*np.minimum(1.,(2891.e3-z)/(.5*g.width))
    delta = gain[j]*factor*3*np.sqrt(5)/(8*np.pi)*(p[:,2]**2-entry[:,2]**2)*(peak>0)
    pair = 100000*d['donor'][ids].astype(int)+d['host'][ids].astype(int)
    take = (z>=1700.e3)&(live>0)
    cohort = d['burial'][ids]<250
    vals = {}
    if case in (*CONTROL,'full','mean','inherited','fine','normalized','balanced'):
        for key in MODELS:
            y = np.zeros(len(z))
            y[take] = sample(key,z[take]/1.e3,p[take],(D>=2)&(D<=8))
            vals[key] = y
    for name,mask in dict(all=cohort,north=cohort&(entry[:,2]>0),south=cohort&(entry[:,2]<=0),
                          **{key:pair==value for key,value in GROUPS.items()}).items():
        use = take&mask
        def mean(v):
            return np.average(v[use],weights=m[use])
        sites.append(dict(**meta,group=name,loss=delta[mask].sum(),initial=mean(np.degrees(np.arcsin(abs(entry[:,2]).clip(0,1)))),
                          final=mean(np.degrees(np.arcsin(abs(p[:,2]).clip(0,1)))),kg=m[use].sum(),depth=mean(z)*.001,
                          **{key:mean(vals[key]) if key in vals else '' for key in MODELS}))
    rows.append(dict(**now,**columns(g.z/1.e3,x),**deep,error=err,loss=delta.sum(),
                     recent=delta[cohort].sum(),common=cross[-4]['chambat'],commonN=cross[-4]['nakiboglu'],
                     commonZ=cross[-4]['zonal'],stress=cross[-3]['chambat'],stressZ=cross[-3]['zonal']))
    print(code,case,round(now['chambat'],3),round(now['zonal'],2),flush=True)


if __name__=='__main__':
    tables = ('scores','cross','dated','sites')
    if sys.argv[1:]==['collect']:
        for name in tables:
            rows = []
            for case in (*CONTROL,*CASES):
                rows.extend(read(OUT/case/(name+'.csv')))
            save(OUT/(name+'.csv'),rows)
    else:
        for case in sys.argv[1:] or (*CONTROL,*CASES):
            rows,cross,dated,sites = [],[],[],[]
            for code in ('local','earth'):
                assess(code,case,rows,cross,dated,sites)
            assert len(rows)==2,case
            model.cache_clear()
            for name,values in zip(tables,(rows,cross,dated,sites)):
                save(OUT/case/(name+'.csv'),values)
