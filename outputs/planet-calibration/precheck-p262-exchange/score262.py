"""Gravity, seismic column, signed thermal budget and exact cohort attribution."""
from functools import lru_cache
from wall262 import OUT,Grid,mf,np,save,data
from score261 import band,observed,MODELS,columns,read,score,fields,rms,prod,DATA
from budget232 import geoids

reference = {}
for model in MODELS:
    z,a,b = observed(model)
    reference[model] = band(z,a+b)


def measures(g,x):
    n,h,s,_ = fields(g.k,x)
    a = band(g.z/1000,x)
    result = {}
    for name,b in reference.items():
        result[name] = prod(a,b)/rms(a)/rms(b)
        result[name+'_diff'] = rms(a-b)/1.e6
    with np.errstate(invalid='ignore'):
        return dict(**score((n,h.sum(0),s)),**columns(g.z/1000,x),**result)


def atl(p):
    lon = np.degrees(np.arctan2(p[:,1],p[:,0]))
    return (lon>=-60)&(lon<0)&(p[:,2]>=0)&(p[:,2]<.5)


@lru_cache(None)
def inputs(code):
    return data(code)


@lru_cache(None)
def grid(n,law,profile='sh08'):
    return Grid(n,law,profile)


def analyze(path,rows,changes,labels,history,curve):
    code,mode,seed,n,sub,count,law = path.stem.split('-')
    meta = dict(code=code,mode=mode,seed=seed,n=n,sub=sub,count=count,law=law)
    g = grid(int(n),law)
    log = read(path.with_suffix('.csv'))
    assert len(log)==250*int(sub)
    def mean(key):
        return np.mean([float(r[key]) for r in log[-20*int(sub):]])
    assert max(float(r['error']) for r in log)<1.e-10
    with np.load(path) as f:
        np.testing.assert_array_equal(f['radii'],g.r)
        series = f['x']
        x = series[0]
        p,z,ids,live,peak,hp,hz,hm = [f[k] for k in ('pos','z','ids','live','maximum','hp','hz','hm')]
    d = inputs(code)
    m = d['mass'][ids]
    live = live.astype(float)
    assert abs(float(log[-1]['thermal'])-((m*live).sum()-hm.sum()))<1.e-10*m.sum()
    assert (z<=2891.e3).all() and (hz<=2891.e3).all()
    for i,v in enumerate(series):
        age = i*5
        geoid = g.k.geoid(v)
        history.append(dict(**meta,age=age,MF0=curve[age],degree2=mf.spectrum(geoid,31)[2]**.5,
                            amplitude=rms(geoid)))
    deep = (z>=1700.e3)&(z<2500.e3)
    box = deep&atl(p)
    hotbox = (hz>=1700.e3)&(hz<2500.e3)&atl(hp)
    back = peak>=2500.e3
    far = (d['donor'][ids]==902)&(d['host'][ids]==101)
    age = d['burial'][ids]
    def frac(a,b):
        return m[a&b].sum()/m[b].sum()
    temp = mean('wall_K') if mode not in ('uniform','closed') else ''
    rows.append(dict(**meta,**measures(g,x),tw=mean('tw'),temperature=temp,
                     erase_tw=mean('cold_tw'),total=m[box].sum(),cold=(m[box]*live[box]).sum(),
                     hot=hm[hotbox].sum(),back=frac(back,box),erased=1-np.average(live[box],weights=m[box]),
                     below=frac(back,deep),far=frac(far,box),age=np.average(age[box],weights=m[box])))
    def cold(use):
        return g.loads(p[use],z[use],m[use]*live[use])
    def warm(use):
        return g.loads(hp[use],hz[use],-hm[use])
    hot = warm(slice(None))
    np.testing.assert_allclose(cold(slice(None))+hot,x,atol=1.e-4,rtol=1.e-7)
    cooled = cold(back&deep)
    first = cold(~back&deep)
    heating = warm((hz>=1700.e3)&(hz<2500.e3))
    together = first+cooled+heating
    mask = (g.z>=1700.e3)&(g.z<2500.e3)
    np.testing.assert_allclose(together,x*mask[:,None],atol=.001,rtol=1.e-7)
    for name,v in dict(noReturn=x-cooled,noWarm=x-hot,noDeepWarm=x-heating,
                       restoreCold=x+g.loads(p[deep],z[deep],m[deep]*(1-live[deep])),noDeep=x-together).items():
        changes.append(dict(**meta,change=name,**measures(g,v)))
    # Allocate exact change to removing the deep band by signed cohort.
    # Differences include the mean removed from each radial shell.
    current = g.k.geoid(x)
    without = current-g.k.geoid(together)
    grad = {k:(2*ref-current-without)/prod(ref,ref) for k,ref in geoids()}
    check = np.zeros_like(x)
    def add(label,lo,v,kg):
        nonlocal check
        check += v
        geo = g.k.geoid(v)
        labels.append(dict(**meta,group=label,lo=lo,box_kg=kg,atl=columns(g.z/1000,v)['atl'],
                           **{key:prod(geo,w) for key,w in grad.items()}))
    add('warm',-1,heating,-hm[hotbox].sum())
    for status,hit in [('first',~back),('return',back)]:
        for who,match in [('farallon',far),('other',~far)]:
            for lo in range(0,250,50):
                a = deep&hit&match&(age>=lo)&(age<lo+50)
                add(who+'_'+status,lo,cold(a),(m[a&box]*live[a&box]).sum())
    np.testing.assert_allclose(check,together,rtol=1.e-7,atol=.001)
    for k in grad:
        np.testing.assert_allclose(sum(a[k] for a in labels[-21:]),
                                   rows[-1][k+'_VR']-changes[-1][k+'_VR'],atol=1.e-8)
    np.testing.assert_allclose(sum(a['atl'] for a in labels[-21:]),rows[-1]['atl'],atol=1.e-6)


def main():
    with np.load(DATA/'historical_geoid/geoid.npz') as f:
        curve = {int(age):mf.spectrum(n,31)[2]**.5 for age,n in zip(f['age_ma'],f['geoid'])}
    rows,changes,labels,history = [],[],[],[]
    for path in sorted(OUT.glob('*-*-*-*-*-*-*.npz')):
        analyze(path,rows,changes,labels,history,curve)
        print(path.stem,rows[-1]['atl'],rows[-1]['chambat_VR'],flush=True)
    for key,out in dict(scores=rows,changes=changes,labels=labels,dated=history).items():
        save(OUT/(key+'.csv'),out)


if __name__=='__main__':
    main()
