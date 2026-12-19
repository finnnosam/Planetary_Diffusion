"""Integrity of all histories and the independent closure tests."""
from pulse264 import OUT,np,read,path,mf,save
from couple264 import CASES
from score264 import CONTROL

def main():
    rows = read(OUT/'scores.csv')
    assert len(rows)==2*(len(CONTROL)+len(CASES))
    assert len(read(OUT/'dated.csv'))==9*len(rows)
    assert len(read(OUT/'stress.csv'))==9*9*2
    steps = []
    for code in ('local','earth'):
        arrays = []
        for case in ('older','cycle1','cycle2'):
            with np.load(OUT/case/path(code).name) as f:
                arrays.append(f['x'][50])
        for x in arrays[1:]:
            for a,b in zip(x,arrays[0]):
                np.testing.assert_allclose(mf.spectrum(a,31),mf.spectrum(b,31),rtol=1.e-6,atol=.001)
        j = mf.alm_index(2,0,31)
        np.testing.assert_allclose(sum(a[:,j] for a in arrays),0.,atol=1.e-4)
        for case in CASES:
            data = read(OUT/case/(code+'-steps.csv'))
            def peak(k):
                return max(float(a[k]) for a in data)
            assert peak('error')<1.01e-7 and peak('defect')<1.1e-7
            if case in ('mean','poloidal','uniform'):
                assert peak('toroid')<1.e-12
            steps.append(dict(code=code,case=case,count=len(data),
                              **{k:peak(k) for k in ('error','defect','toroid','maximum','iterations','saturated')}))
    save(OUT/'integrity.csv',steps)
    for table,keys in [(rows,['error']),(steps,['defect','error','maximum','saturated','toroid']),
                       (read(OUT/'checks.csv'),['reciprocity','double','core','geoid','relief','radial','tangent'])]:
        print(len(table),{k:max(float(r[k]) for r in table) for k in keys})


if __name__=='__main__':
    main()
