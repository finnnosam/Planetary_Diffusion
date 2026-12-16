"""Check how the previous wet mask affects the slab response at each tracked site."""
import csv
import numpy as np
from process224 import OUT, NAMES, series, save
from events224 import interesting


def wet_budget():
    a,x = series()
    levels = []
    for t in range(86):
        with np.load(OUT/f'{t:03}.npz') as f:
            levels.append(float(f['loading']))
    loading = np.array(levels)[:,None]
    k = 3300/2270
    def dry(u):
        return np.where(u<0,u/k,u)
    def loaded(u):
        return np.where(u<0,u*k,u)
    b = x['base']-loading
    d = x['dry_thermal']
    air,swell = x['air'],x['swell']
    lag = x['wet'][:85]>0
    def response(effect):
        return loading+loaded(dry(b+effect)+d)
    old = response(air+swell+x['wet_extra'])
    np.testing.assert_allclose(old,x['ground'],atol=1e-7)
    np.testing.assert_allclose(x['wet_extra'][:85],air[:85]*lag*(k-1),atol=1e-7)
    continuous = loading+loaded(dry(b)+d+air+swell)
    # Vary only the slab response. Keep the plume addition in its original order.
    slab_only = loading+loaded(dry(b+swell)+d+air)
    diff = old-slab_only
    start_dry = b+swell>0
    rows = []
    with (OUT/'controls.csv').open() as f:
        checks = list(csv.DictReader(f))
    for n,o,y in interesting(a,x):
        m = a['region']==n
        w = a['area'][m]
        def avg(z):
            return np.average(z[m],weights=w)
        for t in (o,y):
            row = next(r for r in checks if r['region']==NAMES[n] and int(r['age'])==t)
            np.testing.assert_allclose(avg(continuous[t]),float(row['continuous']),atol=1e-7,rtol=0)
            wet_dry = lag[t]&start_dry[t]&(air[t]<0)
            rows.append(dict(region=NAMES[n],older=o,younger=y,age=t,
                             prior_wet=100*avg(lag[t]),wet_dry=100*avg(wet_dry),
                             full_difference=avg(old[t]-continuous[t]),slab_difference=avg(diff[t]),
                             wet_dry_difference=avg(diff[t]*wet_dry),mean_air=avg(air[t])))
    save(OUT/'amplification.csv',rows)
    np.savez_compressed(OUT/'response.npz',loading=loading,continuous=continuous,slab_only=slab_only)


if __name__=='__main__':
    wet_budget()
