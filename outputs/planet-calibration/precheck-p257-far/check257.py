"""Independent consistency checks across all pass 257 archives."""
import numpy as np
from run257 import OUT,CODES,read,save,dest


def check():
    for code in CODES:
        for n in (48,64):
            runs = read(OUT/'labels.csv')
            arrivals = read(OUT/'arrivals.csv')
            for zone in ('atl','east','carib','india'):
                for label,name in [('total','total'),('pair','pair'),('peak','100')]:
                    expected, = [r for r in arrivals if r['n']==str(n) and r['code']==code and
                                 r['mode']=='native' and r['group']==name and r['region']==zone]
                    for mode,field in [('advected','final'),('entry','start')]:
                        actual, = [r for r in runs if r['code']==code and r['n']==str(n) and
                                   r['group']==label and r['mode']==mode]
                        np.testing.assert_allclose(float(actual[zone+'_kg']),float(expected[field]),rtol=1.e-10)
            for method in ('drift','ages'):
                with np.load(dest(code,n)/(method+'.npz')) as f:
                    assert f['errors'].max()<1.e-6
                    m = f['w'].sum()
                expected, = [r for r in arrivals if r['n']==str(n) and r['code']==code and
                             r['mode']=='native' and r['group']=='pair' and r['region']=='atl']
                np.testing.assert_allclose(m,float(expected['final']),rtol=1.e-10)
        effects = {r['off']:r for r in read(OUT/'effects.csv') if r['code']==code}
        results = {r['mode']:r for r in read(OUT/'results.csv') if r['n']=='48' and r['code']==code}
        for a,b in [('full','normal'),('701','701')]:
            for key in ('chambat_VR','nakiboglu_VR','cap_km','atl','east','india'):
                np.testing.assert_allclose(float(effects[a][key]),float(results[b][key]),atol=1.e-9,rtol=0)
        if code=='local':
            for key in ('chambat_VR','nakiboglu_VR','cap_km','atl','east','india'):
                np.testing.assert_allclose(float(effects['matched'][key]),float(effects['rotate_host'][key]),
                                           atol=1.e-9,rtol=0)
        for label,a,b,c in [('older_vs_peak','older','peak','both'),
                             ('older_vs_later','older','later','sides'),
                             ('early_vs_middle','ancient','125','older')]:
            row = dict(code=code,drivers=label)
            for key in ('atl_kg','deep','share','atl','lon','depth'):
                row[key] = sum(float(effects[m][key])*s for m,s in [('full',1),(a,-1),(b,-1),(c,1)])
            yield row
        for name in [str(n) for n in (48,64)]+['tie'+k for k in effects]:
            rows = read(OUT/f'{code}-{name}/checks.csv')
            assert [int(r['t']) for r in rows]==list(range(249,-1,-1))
            assert all(0<=float(r['err'])<1.e-10 for r in rows)


if __name__=='__main__':
    save(OUT/'interactions.csv',list(check()))
