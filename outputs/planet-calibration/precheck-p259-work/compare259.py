"""Transported profiles and historical degree amplitudes, aligned by age only."""
import numpy as np
from audit259 import (OUT,LAST,base,L,CODES,KEYS,path,save,thermal,evaluate,score,
                      budget,mf,DATA,R)
from compare257 import columns
from outer259 import setup
from work259 import WIDTH


def main():
    setup()
    grid = base.Thermal(48,1,L)
    stage = np.load(LAST/'vel.npy')[np.maximum(1,np.arange(0,251,5))]
    hist,rows = [],[]
    with np.load(DATA/'historical_geoid/geoid.npz') as f:
        np.testing.assert_array_equal(f['age_ma'],np.arange(0,251,5))
        def degree2(a):
            return mf.spectrum(a,31)[2]**.5
        curves = {k:np.array([degree2(a) for a in f[k]]) for k in ('geoid','geoid_nolvv')}
        omit = f['geoid_nolvv_interpolated']
    for code in CODES:
        for key in KEYS:
            for variant,profile in [('', 'sh08'),('-outer','continuation')]:
                with np.load(path(code,key+variant)) as f:
                    x = f['x']
                    z = np.stack([thermal(grid,c) for c in f['free']+f['upper']])
                    law = 'P' if key in ('P','full') else 'T'
                    free,_ = evaluate(grid.r,x,z,law,None,profile)
                    np.testing.assert_allclose(free[:,2],f[law.lower()],rtol=1.e-4,atol=.01)
                vel = stage if key in ('full','dynamic') else None
                y,w = evaluate(grid.r,x,z,law,vel,profile)
                meta = dict(code=code,key=key,profile=profile)
                data = []
                for i,(n,h,s) in enumerate(y):
                    model = degree2(n)
                    values = budget(w,i,1,24)
                    hist.append(dict(**meta,age=5*i,degree2=model,MF0=curves['geoid'][i],
                                     smooth=curves['geoid_nolvv'][i] if not omit[i] else '',**values))
                    data.append(values)
                # The empty start produces a large transient. Report the last 100 Myr separately.
                recent = data[:21]
                avg = {k:np.mean([r[k] for r in recent]) for k in ('lid','diss','body','phase','outer')}
                high = sum(r['lid']>r['body'] for r in recent)
                rows.append(dict(**meta,**budget(w,0,1,24),**score(y[0]),above=high,
                                 **{'mean_'+k:v for k,v in avg.items()},
                                 **columns((R-grid.r[:-8])/1.e3,x[0,:-8])))
    save(OUT/'profiles.csv',rows)
    save(OUT/'dated.csv',hist)
    print('outer km',WIDTH/1000)


if __name__=='__main__':
    main()
