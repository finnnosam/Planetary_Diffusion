"""Check ancestry, controls, budgets, endpoint operators and crossing identities."""
import numpy as np
from run254 import OUT, PRIOR, read, save, LAW
from cross254 import CASES


def main():
    names = {f'{code}-{k}-{l}-1' for code in ('local','EEE') for k in CASES for l in (8,12)}
    results = {r['name']:r for r in read(OUT/'results.csv')}
    assert set(results)==names
    for file,count in [('paths',32),('pairs',112),('effects',28),('basal',384),('seismic',768),
                       ('regions',68),('profiles',272),('stress',64),('summary',32)]:
        rows = read(OUT/(file+'.csv'))
        assert len(rows)==count,(file,len(rows))
    for r in read(OUT/'stress.csv'):
        a = results[r['name']]
        if a['mode'][-1]==r['law']:
            for key in ['chambat_VR','nakiboglu_VR','cap_km','rms']:
                np.testing.assert_allclose(float(a[key]),float(r[key]),atol=1.e-12)
    ancestors,inputs,last = {},{},{}
    closure = moment = 0.
    for name in sorted(names):
        code,key,l,_ = name.split('-')
        folder = OUT/name
        log = read(folder/'checks.csv')
        assert [int(r['t']) for r in log]==list(range(249,-1,-1))
        src = [[float(r[k]) for k in ['paid','area']] for r in log]
        np.testing.assert_array_equal(src,inputs.setdefault(code,src))
        closure = max(closure,max(float(row[k]) for row in log for k in ('volume','thermal','tracer')))
        motion = read(folder/'motion.csv')
        assert len(motion)==250
        moment = max(moment,sum(float(r['error']) for r in motion))
        rows = read(folder/'track.csv')
        assert int(rows[-1]['t'])==0 and abs(float(rows[-1]['paid'])-1)<1.e-10
        for age,prefix in [(125,key[:1]),(75,key[:2])]:
            for k,data in enumerate([rows,log,motion]):
                old = [r for r in data if int(r['t'])>=age]
                assert old==ancestors.setdefault((code,l,prefix,k),old)
        with np.load(folder/'final.npz') as v:
            assert np.isfinite(v['x']).all()
            np.testing.assert_array_equal(v['y'],v[key[-1]])
            if len(set(key))==1:
                parent = PRIOR/f'{code}-{LAW[key[0]]}-{l}-1'
                with np.load(parent/'final.npz') as ref:
                    for k in ('x','r','a','y'):
                        np.testing.assert_array_equal(v[k],ref[k])
                prev = next(r for r in read(parent/'track.csv') if r['group']=='single' and r['t']=='0')
                for k in ('smean2','s40rts','depth','lat','lon'):
                    np.testing.assert_allclose(float(rows[-1][k]),float(prev[k]),atol=1.e-10)
        last[name] = rows[-1]
    assert closure<1.e-10 and moment<.001
    for item in read(OUT/'pairs.csv'):
        for field,k1,k2 in [('depth','sample','flow'),('north','sample_n','flow_n')]:
            np.testing.assert_allclose(float(item[field]),float(item[k1])+float(item[k2]),atol=1.e-8)
    delivery = read(OUT/'delivery.csv')
    assert sum(int(r['count']) for r in delivery)==11200
    assert all(0<=int(r['changed'])<=int(r['count']) for r in delivery)
    # Retain the full paired contrasts so ranges are reproducible without
    # treating different epochs or the two resolutions as independent samples.
    paths = {r['name']:r for r in read(OUT/'paths.csv')}
    diffs = []
    for r in read(OUT/'pairs.csv'):
        if len(r['which'])!=1:
            continue
        i = int(r['which'])
        a,b = [paths[f"{r['code']}-{k}-{r['degree']}-1"] for k in (r['p'],r['q'])]
        assert r['p'][i]=='P' and r['q'][i]=='T'
        diffs.append(dict(code=r['code'],degree=r['degree'],start=(250,125,75)[i],
                          p=r['p'],q=r['q'],**{k:float(b[k])-float(a[k]) for k in
                          ('change','lat','depth','smean2','s40rts','deep','base','delta_n','sheet_n',
                           'later_n','own_n','prior_n','sheet','later','own','prior','first1700')}))
    assert len(diffs)==48
    save(OUT/'contrasts.csv',diffs)
    for i in ('0','1','2'):
        for r in read(OUT/'effects.csv'):
            if r['axes']!=i:
                continue
            paired = [v for v in diffs if v['code']==r['code'] and v['degree']==r['degree']
                      and v['start']==(250,125,75)[int(i)]]
            assert len(paired)==4
            for k in ('change','lat','depth','smean2','s40rts','deep','base','sheet','later'):
                np.testing.assert_allclose(float(r[k]),np.mean([p[k] for p in paired]),atol=1.e-10)
    print('verified',len(last),'endpoints and 8 controls, maximum errors',closure,moment)


if __name__=='__main__':
    main()
