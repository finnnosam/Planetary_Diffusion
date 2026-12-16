"""Cross-check the additive reconstruction and measure the wet-mask interaction."""
import numpy as np
from record224 import OUT, ROOT, RUN, forced, NAMES
from process224 import read, solve, series, save
from events224 import interesting
from scripts.earth_event_atlas import coords


def controls():
    sim,_ = forced.resume(ROOT,85,RUN)
    a,x = series()
    rows = []
    for n,o,y in interesting(a,x):
        m = a['region']==n
        w = a['area'][m]
        def mean(arr):
            return np.average(arr[m],weights=w)
        def centre(t):
            lon,lat = coords(a['pos'][t])
            return mean(lon),mean(lat)
        for t in (o,y):
            d = read(f'{t:03}')
            for label,dyn,field,level in [('no slab',d['swell'],'no_slab','no_sea'),
                                          ('no wet multiplier',d['air']+d['swell'],'no_extra','plain_sea')]:
                h,s = solve(sim,d,t,dyn)
                np.testing.assert_allclose(h[d['nodes']],x[field][t],atol=1e-7,rtol=0)
                np.testing.assert_allclose(s,x[level][t],atol=1e-7,rtol=0)
            # Replace the binary prior-step wet mask with the existing continuous rule.
            # Keep all material histories fixed. This does not rerun the erosion.
            sim.p['mantle_water_rule'] = 'continuous'
            h,s = solve(sim,d,t,d['air']+d['swell'])
            sim.p['mantle_water_rule'] = 'lagged'
            continuous = h[d['nodes']]
            lon,lat = centre(t)
            rows.append(dict(region=NAMES[n],age=t,older=o,younger=y,lon=lon,lat=lat,
                             continuous=mean(continuous),continuous_sea=s,
                             continuous_flood=100*mean(continuous<=s),
                             air=mean(x['air'][t]),lag_wet_pct=100*mean(x['wet'][t]),
                             wet_impact=mean(x['wet_effect'][t]),
                             ground=mean(x['ground'][t]),sea=mean(x['sea'][t]),
                             no_slab_ground=mean(x['no_slab'][t]),no_slab_sea=mean(x['no_sea'][t]),
                             no_slab_flood=100*mean(x['no_slab'][t]<=x['no_sea'][t]),
                             no_extra_flood=100*mean(x['no_extra'][t]<=x['plain_sea'][t])))
    save(OUT/'controls.csv',rows)


if __name__=='__main__':
    controls()
