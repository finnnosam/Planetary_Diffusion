"""Matched geometry, direct seismic comparisons and identical observation operators."""
import csv
import ducc0
import numpy as np

from run233 import OUT, ADOPTED, save, mf
from budget232 import R, L, metrics, compare_depth, kernels, fields, earth, prod, rms, sources
from source232 import responses
from sites229 import OUT as OLD, masks
from maps230 import terrain

ARMS = ['control','profile','drift']


def history(arm):
    with (OUT/arm/'history.csv').open() as f:
        return {int(r['age']):r for r in csv.DictReader(f)}


def scores():
    geography,heights,flow,checks = [],[],[],[]
    a = dict(np.load(OLD/'sites.npz'))
    regions = masks(a)
    tr = dict(np.load(ADOPTED/'lagged-tracks.npz'))
    np.testing.assert_array_equal(tr['site'],a['site'])
    fixed = tr['key'][85]>=0
    for arm in ARMS:
        rows = history(arm)
        assert list(rows)==list(range(85,-1,-1))
        with np.load(OUT/arm/'tracks.npz') as d:
            ground,dynamic = d['ground'],d['dyn']
        np.testing.assert_array_equal(np.isfinite(ground),tr['key'][:86]>=0)
        for t,row in rows.items():
            for name,region in regions.items():
                for cohort,sample in [('common',fixed),('available',tr['key'][t]>=0)]:
                    take = sample & region
                    def mean(v):
                        return np.average(v[t,take],weights=a['area'][take])
                    heights.append(dict(arm=arm,age=t,region=name,cohort=cohort,count=take.sum(),
                                        ground=mean(ground),dyn=mean(dynamic),sea=float(row['sea']),
                                        change=mean(ground)-mean(tr['ground'])))
            if t%5:
                continue
            with np.load(OUT/arm/f'{t:03}.npz') as d:
                k = kernels(tuple(d['radii']))[1]
                h = k.surface(d['loads'])[0]/3300
                np.testing.assert_allclose(rms(h,1,31),float(row['rms']))
                flow.append(dict(arm=arm,age=t,rms=rms(h,1,31),long_m=rms(h,1,3),
                                 middle_m=rms(responses(d['radii'],d['loads'])['middle'][1],1,31)))
                for mode in ('raw','marine'):
                    stats = terrain(d[mode].reshape(180,360))
                    stats['low_pct'] = stats.pop('bands_pct_land')[0]
                    geography.append(dict(arm=arm,age=t,mode=mode,**stats))
        checks.append(dict(arm=arm,water_error=max(abs(float(r['water'])-1335e6) for r in rows.values()),
                           peak=max(float(r['peak']) for r in rows.values()),
                           balance=max(abs(float(r['supplied'])-float(r['remaining'])-float(r['exited']))
                                       /float(r['supplied']) for r in rows.values()),
                           sea=rows[0]['sea'],supplied=rows[0]['supplied'],exited=rows[0]['exited']))
    for filename,table in [('heights',heights),('checks',checks),('flow',flow),('geography',geography)]:
        save(OUT/(filename+'.csv'),table)


def positive(x):
    y = x.copy()
    y[:,0] = 0.
    for i,a in enumerate(y):
        m = ducc0.sht.synthesis_2d(alm=a[None],spin=0,lmax=31,geometry='GL',ntheta=64,nphi=128)
        y[i] = ducc0.sht.analysis_2d(map=np.maximum(m,0),spin=0,lmax=31,geometry='GL')[0]
    return y


def compare(cases):
    tests,source,aligned = [],[],[]
    for model in ('smean2','s40rts'):
        for fast in (False,True):
            _,ls = earth.density_loads(model,fast,300.)
            cases[model+(' fast' if fast else '')] = (R-np.array([z for z,_ in ls])*1000,
                                                      np.stack([v for _,v in ls]))
    targets = {}
    for model in ('smean2','s40rts'):
        a,b = cases[model]
        for tag,u in [('original',b),('positive',positive(b))]:
            targets[model,tag] = responses(a,u)['middle'][1]
    for arm,(r,x) in cases.items():
        if arm in ARMS:
            for label,k in zip(('open','partial'),kernels(tuple(r))):
                n,h,s,_ = fields(k,x)
                stats = compare_depth(s)[0] if label=='partial' else {}
                tests.append(dict(arm=arm,interface=label,**metrics(n,h.sum(0)),
                                  depth_km=stats.get('cap_km'),depth_corr=stats.get('cap_corr')))
        for tag,u in [('original',x),('positive',positive(x))]:
            if arm.endswith(' fast') and tag=='positive':
                continue
            if arm=='smean2' and tag=='positive':
                np.testing.assert_allclose(u,cases['smean2 fast'][1],atol=1.e-6)
            h = responses(r,u)['middle'][1]
            for l,j in [(1,31),(2,8),(2,2),(4,4)]:
                source.append(dict(arm=arm,mode=tag,band=f'{l}-{j}',relief_m=rms(h,l,j)))
                if arm in ('smean2','s40rts') or arm.endswith(' fast'):
                    continue
                for model in ('smean2','s40rts'):
                    y = targets[model,tag]
                    aligned.append(dict(arm=arm,mode=tag,band=f'{l}-{j}',model=model,
                                        ratio=rms(h,l,j)/rms(y,l,j),
                                        corr=prod(h,y,l,j)/(rms(h,l,j)*rms(y,l,j))))
    save(OUT/'middle.csv',source)
    save(OUT/'alignment.csv',aligned)
    if tests:
        save(OUT/'gravity.csv',tests)


if __name__=='__main__':
    scores()
    cases = {'E3':next((r,x) for name,r,x in sources() if name=='E3 thermodynamic')}
    for arm in ARMS:
        with np.load(OUT/arm/'000.npz') as d:
            cases[arm] = d['radii'],d['loads']
    compare(cases)
