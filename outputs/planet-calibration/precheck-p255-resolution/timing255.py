"""Compare the initial offset with subsequent displacement in matched grids."""
import numpy as np
from run255 import folder, base, save, OUT, KEYS, CODES
from cross254 import summarize


def contrast(code,key,n):
    paths = [folder(code,key,n,1,l) for l in (16,24)]
    a,b = map(summarize,paths)
    row = dict(code=code,mode=key,n=n)
    for k in ('depth125','depth75','depth','first1700','change','later','own','prior','sheet'):
        row[k] = b[k]-a[k]
    np.testing.assert_allclose(row['change'],row['depth']-row['depth75'],atol=1.e-9)
    for l,p,r in zip((16,24),paths,(a,b),strict=True):
        for k in ('peak','rebound','late_change'):
            row[k+str(l)] = r[k]
        with np.load(p/'weights.npz') as f:
            by_degree = (f['u'].conj()*f['v']).real.sum((0,1))
            np.testing.assert_allclose(by_degree.sum(),r['later'],atol=1.e-7)
            if l==24:
                row['new'] = by_degree[base.mf.alm_l(l)>16].sum()
    row['shared'] = row['later']-row['new']
    return row


if __name__=='__main__':
    save(OUT/'timing.csv',[contrast(c,k,n) for n in (48,64) for c in CODES for k in KEYS])
