"""Compare trajectory and projection changes separately on both supplies."""
from history267 import CASES,Stream,Grid,OUT,CODES,sys,np,supply
from smooth267 import Smooth
from audit266 import Study,DEGREES,BOXES,read,save,BANDS,UNIT,allocate
from pulse264 import J,rms
from functools import lru_cache


def name(code,case):
    return OUT/case/(code+'-limited-262-9-1-2048-open.npz')


@lru_cache(None)
def projector(case):
    if case in ('control','stream'):
        return Grid()
    if case in ('smooth','exchange'):
        return Smooth()
    return Stream(paired=True)


def inside(region,p):
    west,south = BOXES[region]
    lon = np.rad2deg(np.arctan2(p[:,1],p[:,0]))
    lat = np.rad2deg(np.arcsin(p[:,2].clip(-1,1)))
    return (lon>=west)&(lon<west+60)&(lat>=south)&(lat<south+30)


def assess(a,d,code,case,baseline):
    file = name(code,case)
    g = projector(case)
    meta = dict(code=code,case=case)
    log = read(file.with_suffix('.csv'))
    assert len(log)==500 and min(float(r['gap']) for r in log)>=0.
    err = max(float(r['error']) for r in log)
    assert err<1.e-10
    np.testing.assert_allclose([float(r['tw']) for r in log],15.,atol=1.e-8)
    with np.load(file) as f:
        p,z,ids,live,peak,hp,hz,hm = [f[k] for k in ('pos','z','ids','live','maximum','hp','hz','hm')]
        series = f['x']
    m = live*d['mass'][ids]
    assert (live>=0).all() and (live<=1).all() and (hm>=0).all()
    np.testing.assert_allclose(m.sum()-hm.sum()+float(log[-1]['export'])+7500*UNIT,d['mass'].sum(),rtol=1.e-10)
    np.testing.assert_allclose(d['mass'][ids].sum()+float(log[-1]['rock_exit']),d['mass'].sum(),rtol=1.e-10)
    x = series[0]
    hot = g.loads(hp,hz,-hm)
    old = d['burial'][ids]>=250
    back = old&(peak>=2500.e3)&(z<2500.e3)
    def cold(use):
        return g.loads(p[use],z[use],m[use])
    parts = dict(heat=hot,oldBack=cold(back),oldOther=cold(old&~back),recent=cold(~old))
    np.testing.assert_allclose(sum(parts.values()),x,atol=.001,rtol=1.e-7)
    heat = np.load(file.parent/(code+'-heat.npy'),mmap_mode='r')
    np.testing.assert_allclose(heat[0],hot,atol=.001,rtol=1.e-7)
    a.analyze(x,dict(**meta,age=0),parts)
    common = a.g.loads(p,z,m)+a.g.loads(hp,hz,-hm)
    other = a.score(common)
    volume = ''
    if case in ('volume','both','exchange'):
        rows = read(file.parent/(code+'-volume.csv'))
        volume = sum(float(r['added']) for r in rows)
        assert len(rows)==500
        np.testing.assert_allclose(volume,sum(float(r['outflow']) for r in rows),rtol=1.e-10)
        volume /= 1.e18
    a.rows['scores'].append(dict(**meta,**a.score(x),common=other['chambat'],commonN=other['nakiboglu'],
        commonFlow=other['flow'],volume=volume,exited=float(log[-1]['rock_exit'])/1.e21,
        hot=hm.sum()/UNIT,cold=m.sum()/UNIT,error=err))
    for t in (0,50,100,150,200,250):
        y = series[t//5]
        a.rows['dated'].append(dict(**meta,age=t,flow=a.flow@y[:,J].real,degree2=rms(g.k.geoid(y),2,2),
                                    mf0=a.mf0[t]))
    for label,v in parts.items():
        a.rows['endpoint'].append(dict(**meta,source=label,flow=a.flow@v[:,J].real))
    for region in BOXES:
        here = inside(region,p)&(z>=1700.e3)&(z<2500.e3)
        t = here&back
        a.rows['inventory'].append(dict(**meta,region=region,cold=m[here].sum()/1.e20,
                   older=m[here&old].sum()/1.e20,returns=m[t].sum()/1.e20,rock=d['mass'][ids[t]].sum()/1.e20,
                   heat=hm[inside(region,hp)&(hz>=1700.e3)&(hz<2500.e3)].sum()/1.e20))
    if baseline is not None:
        allocate(g.k.geoid(sum(baseline.values())),g.k.geoid(x),
                 {k:g.k.geoid(v-baseline[k]) for k,v in parts.items()},meta,a.rows['effects'])
    print(code,case,round(a.rows['scores'][-1]['chambat'],4),flush=True)
    return parts


def main(cases):
    a = Study()
    a.rows['inventory'] = []
    for code in CODES:
        d = supply(code,500)
        baseline = assess(a,d,code,'control',None)
        for case in cases:
            if case!='control':
                assess(a,d,code,case,baseline)
    for label,rows in a.rows.items():
        if rows:
            save(OUT/(label+'.csv'),rows)


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
