"""Cross-check the complete pass without replaying transport."""
import numpy as np
from states259 import OUT,LAST,read


def main():
    def records(name,count):
        data = read(OUT/f'{name}.csv')
        assert len(data)==count,(name,len(data))
        return data
    dated = records('dated',16*51)
    modern = records('profiles',16)
    generated = records('generated',8)
    old = {(r['code'],r['key']):r for r in read(LAST/'results.csv')
           if r['n']=='48' and r['key']==r['end']}
    for row in modern:
        subset = [r for r in dated if all(r[k]==row[k] for k in ('code','key','profile'))]
        assert [int(r['age']) for r in subset]==list(range(0,251,5))
        assert [int(r['age']) for r in subset if r['smooth']=='']==[190]
        if row['profile']=='sh08':
            target = old[row['code'],row['key']]
            for k in ('chambat_VR','nakiboglu_VR','cap_km','long_m','rms','atl','east','india','carib'):
                np.testing.assert_allclose(float(row[k]),float(target[k]),rtol=1.e-5,atol=1.e-6)
    for row in dated+generated+read(OUT/'work.csv'):
        body,phase,pol,tor,diss,outer,err = [float(row[k]) for k in
                                            ('body','phase','pol','tor','diss','outer','error')]
        assert 0<=outer<=diss and err<1.e-6
        np.testing.assert_allclose(body+phase+pol+tor,diss,atol=1.e-10,rtol=1.e-6)
    assert max(float(r['residual']) for r in records('phase',8))<1.e-6
    records('wang',8*412)
    records('sites',8*76)
    records('crossings',8*3)
    records('resolution',24)
    print('Verified all 16 histories, 8 generated calculations and 8 matched Earth endpoints.')


if __name__=='__main__':
    main()
