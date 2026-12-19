"""Compare positions, full signed columns and endpoint responses on identical loads."""
import numpy as np
from run258 import OUT,BEFORE,prior,dest,L,base,save,read,masks,CODES
from compare257 import tile,columns,score
from budget257 import center


def compare(code,n,key,g):
    folder = dest(code,n,key)
    log = read(folder/'checks.csv')
    assert [int(r['t']) for r in log]==list(range(249,-1,-1))
    error = max(float(r['err']) for r in log)
    assert error<1.e-10
    with np.load(prior(code,n)/'source.npz') as f:
        use = masks(f)[0]
        supplied = f['mass'][use].sum()
        np.testing.assert_allclose(float(log[-1]['paid']),f['mass'].sum(),rtol=1.e-12)
    with np.load(folder/'result.npz') as f:
        x,z = f['x'],f['z']
        a = f['labels'][0]*g.volume
        outputs = {k:f[k] for k in f.files if k not in ('x','z','labels')}
    deep = (z>=1700)&(z<2500)
    layer = a[deep].sum(0)
    box = tile(g)
    atl = layer[box==23].sum()
    for name,v in outputs.items():
        row = dict(code=code,n=n,key=key,end=name,err=error,depth=z@a.sum((1,2))/a.sum(),
                   lon=center(a.sum(0),g),deep_lon=center(layer,g),deep=layer.sum()/supplied,
                   share=atl/layer.sum(),mass=atl/1.e19,western=layer[(box==22)|(box==28)].sum()/1.e19,
                   **columns(z,x[:-8]),**score(v))
        if key==name=='P':
            old, = [r for r in read(BEFORE/'results.csv') if r['code']==code and int(r['n'])==n
                    and r['mode']=='normal']
            for k in ('atl','east','india','carib','chambat_VR','nakiboglu_VR','cap_km'):
                np.testing.assert_allclose(row[k],float(old[k]),atol=1.e-8,rtol=0.)
        yield row


if __name__=='__main__':
    rows = []
    for n in (48,64):
        g = base.Thermal(n,1,L)
        for code in CODES:
            for f in sorted(OUT.glob(f'{code}-{n}-*/result.npz')):
                rows.extend(compare(code,n,f.parent.name.split('-')[-1],g))
    assert rows
    save(OUT/'results.csv',rows)
