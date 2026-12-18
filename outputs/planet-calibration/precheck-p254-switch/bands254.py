"""Resolve the vertical-motion contribution by face, period and flow degree."""
import numpy as np
from run254 import OUT, mf, read, save
from cross254 import CASES


def main():
    rows = []
    periods = np.repeat([50,25,0],25)
    for code in ('local','EEE'):
        for degree in (8,12):
            names = [f'{code}-{key}-{degree}-1' for key in CASES]
            u,v = [],[]
            for name in names:
                with np.load(OUT/name/'weights.npz') as f:
                    u.append(f['u'][:,0].conj().copy())
                    v.append(f['v'])
            z = np.linspace(300.,2891.,u[0].shape[1])
            bins = [300,1000,1700,2500,2892]
            levels = np.array([1,3,5,9,13])
            degree_idx = np.searchsorted(levels,mf.alm_l(degree),side='right')-1
            idx = np.searchsorted(bins,z,side='right')-1
            # Degree zero is exactly absent. Its index has no influence.
            cells = (periods[:,None,None]//25*16+idx[None,:,None]*4+
                     degree_idx.clip(min=0)[None,None,:])
            for i,a in enumerate(CASES):
                for j,b in enumerate(CASES):
                    if i>=j or (sum(x!=y for x,y in zip(a,b))!=1 and (i,j)!=(0,7)):
                        continue
                    def hist(x):
                        return np.bincount(cells.ravel(),weights=x.real.ravel(),minlength=48)
                    sampled = hist((u[j]-u[i])*(v[j]+v[i])*.5)
                    flow = hist((u[j]+u[i])*(v[j]-v[i])*.5)
                    p, = [p for p in read(OUT/'pairs.csv') if p['code']==code and
                          int(p['degree'])==degree and p['p']==a and p['q']==b]
                    np.testing.assert_allclose([sampled.sum(),flow.sum()],
                        [float(p['sample']),float(p['flow'])],atol=1.e-7)
                    for k in np.unique(cells):
                        rows.append(dict(code=code,degree=degree,p=a,q=b,young=k//16*25,
                                         top=bins[k//4%4],lo=levels[k%4],sample=sampled[k],
                                         flow=flow[k],total=sampled[k]+flow[k]))
    save(OUT/'bands.csv',rows)


if __name__=='__main__':
    main()
