"""Check complete histories, then split gravity changes in both evaluation orders."""
import numpy as np
from run258 import OUT,CODES,read,save,dest

KEYS = {48:('P','T','PT','TP','fixed','conv','full','nospin','dynamic','buriedP','buriedT'),
        64:('P','T','full','dynamic')}


def verify():
    expected = {(code,n,k) for code in CODES for n,keys in KEYS.items() for k in keys}
    markers = read(OUT/'cross.csv')
    assert len(markers)==len(expected)
    assert {(r['code'],int(r['n']),r['key']) for r in markers}==expected
    assert all(float(r['live'])==1. for r in markers)
    def ledger(code,n,k):
        rows = read(dest(code,n,k)/'checks.csv')
        assert [int(r['t']) for r in rows]==list(range(249,-1,-1))
        return np.array([[float(r[f]) for f in ('paid','volume','err')] for r in rows])
    error = 0.
    for code,n,k in sorted(expected):
        a = ledger(code,n,k)
        np.testing.assert_allclose(a[:,:2],ledger(code,n,'P')[:,:2],rtol=1.e-12,atol=0.)
        error = max(error,a[:,2].max())
    angle = max(float(r['err']) for r in markers)
    assert error<1.e-10 and angle<1.e-6
    print(len(expected),'cases. Max closure',error,'angle',angle)
    motion = read(OUT/'motion.csv')
    assert [int(r['t']) for r in motion]==list(range(1,251))
    print('Max missing %',max(float(r['missing']) for r in motion))


def split():
    end = {(r['code'],r['key'],r['end']):r for r in read(OUT/'results.csv') if r['n']=='48'}
    matrix = {(r['code'],r['key'],r['lid']):r for r in read(OUT/'matrix.csv')}
    data = {(r['code'],r['source'],r['key'],r['name']):r for r in read(OUT/'bird.csv')}
    for code in CODES:
        for base,key in [('P','full'),('P','buriedP'),('T','dynamic'),('T','buriedT')]:
            for field in ['chambat_VR','nakiboglu_VR']:
                a,b = (float(end[code,k,base][field]) for k in (base,key))
                for name in ('stage','bird'):
                    c,d = (float(data[code,k,key,name][field]) for k in (base,key))
                    if name=='stage':
                        np.testing.assert_allclose([c,d],[float(matrix[code,base,key][field]),
                                                         float(end[code,key,key][field])],atol=1.e-10)
                    # Evaluate the surface change on both density fields and vice versa.
                    surface = .5*((c-a)+(d-b))
                    transport = .5*((b-a)+(d-c))
                    assert abs(surface+transport-(d-a))<1.e-12
                    yield dict(code=code,key=key,field=field,name=name,start=a,free=b,
                               imposed=c,end=d,delta=d-a,surface=surface,transport=transport)


if __name__=='__main__':
    verify()
    save(OUT/'split.csv',list(split()))
