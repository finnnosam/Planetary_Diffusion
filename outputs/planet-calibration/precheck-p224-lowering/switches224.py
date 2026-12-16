"""Test one-step exposure to the previous wet flag at the arrival grid node."""
import numpy as np
from events224 import OUT, series, read, interesting, save, NAMES


def main():
    a,x = series()
    r = read('response')
    s = r['loading']
    k = 3300/2270
    prior = x['early_z'][1:]<0
    wet = x['wet'][:-1].astype(bool)
    assert not ((wet!=prior)&(x['nodes'][:-1]==x['nodes'][1:]))[:-1].any()
    b = (x['base']+x['swell']-s)[:-1]
    def evaluate(flag):
        v = b+x['air'][:-1]*np.where(flag,k,1.)
        u = np.where(v<0,v/k,v)+x['dry_thermal'][:-1]
        return s[:-1]+np.where(u<0,u*k,u)
    np.testing.assert_allclose(evaluate(wet),x['ground'][:-1],atol=1e-7)
    transported = evaluate(prior)
    rows,details = [],[]
    for n,o,y in interesting(a,x):
        m = a['region']==n
        onset = wet[y:o]&~x['wet'][y+1:o+1].astype(bool)&m
        mismatch = onset&~prior[y:o]
        def effect(d):
            return np.average(d[m],weights=a['area'][m])
        step = x['ground'][y:o]-x['ground'][y+1:o+1]
        diff = x['ground'][y:o]-transported[y:o]
        exact = x['exact'][y:o]&x['exact'][y+1:o+1]
        rows.append(dict(region=NAMES[n],older=o,younger=y,onsets=onset.sum(),
                         arrived_wet=mismatch.sum(),arrived_wet_exact=(mismatch&exact).sum(),
                         unique_sites=mismatch.any(0).sum(),down100=(onset&(step<-100)).sum(),
                         down100_arrival=(mismatch&(step<-100)).sum(),
                         carry_effect_first=effect(x['ground'][o]-transported[o]),
                         carry_effect_last=effect(x['ground'][y]-transported[y]),
                         median_effect= np.median(diff[mismatch]) if mismatch.any() else np.nan))
        if o-y != 5:
            continue
        for i,j in zip(*np.where(onset)):
            t = i+y
            p = x['nodes'][t+1,j]
            q = x['nodes'][t,j]
            details.append(dict(region=NAMES[n],site=a['site'][j],lon=a['cells'][j]%360-179.5,
                                lat=89.5-a['cells'][j]//360,older=t+1,younger=t,exact=int(exact[i,j]),
                                departed=p,arrived=q,prior_local_z=x['early_z'][t+1,j],arrived_wet=int(mismatch[i,j]),
                                before=x['z'][t+1,j],after=x['z'][t,j],ground_change=step[i,j],
                                air_change=x['air'][t,j]-x['air'][t+1,j],wet_term=x['wet_extra'][t,j],
                                old_mask_change=step[i,j]-diff[i,j],
                                continuous_change=r['continuous'][t,j]-r['continuous'][t+1,j]))
    save(OUT/'switches.csv',rows)
    save(OUT/'examples.csv',details)


if __name__=='__main__':
    main()
