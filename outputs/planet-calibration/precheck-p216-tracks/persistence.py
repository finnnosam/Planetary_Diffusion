"""Classify the last resolved crossing for today's water. Each site counts once."""
import numpy as np

from collect import OUT, CACHE
from measure import load, classify, regions, AGES, curves
from planet_grid.sphere_graph import CubeSphere
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import grid, reduce_grid
from scripts.earth_event_atlas import save
from scripts.earth_relief import sample


def last(z,sea,step):
    # Move backwards only as far as the first dry sample or a data gap.
    pending = z[0]<=0
    state = np.full(len(pending),-1)
    since = np.full(len(pending),-1)
    for i in range(step,len(z),step):
        x,y = z[i],z[i-step]
        cat = classify(x,y,sea[i-step]-sea[i])
        crossed = pending & (cat>=0)
        since[crossed] = AGES[i-step]
        state[crossed] = cat[crossed]
        pending &= x<=0
    state[pending] = 4
    return state,since


def duration(vals,w,masks,out=OUT):
    """Trapezoidal integration of wet indicators on the same sites at all dates."""
    rows = []
    for mode,d in zip(['raw','marine'],vals):
        for start in (200,250):
            for step in (5,10):
                z = d[:,:start//5+1:step//5]
                complete = np.isfinite(z).all(axis=(0,1))
                for region,mask in masks.items():
                    ok = mask & complete
                    r = dict(region=region,mode=mode,start=start,step=step,area=w[ok].sum(),
                             coverage=100*w[ok].sum()/w[mask].sum())
                    for side,h in zip(['earth','sim'],z):
                        wet = h[:,ok]<=0
                        time = np.trapezoid(wet.astype(float),dx=step,axis=0)
                        crossings = (wet[:-1]&~wet[1:]).sum(0)
                        r[side+'_myr'] = np.average(time,weights=w[ok])
                        r[side+'_crossings'] = np.average(crossings,weights=w[ok])
                    rows.append(r)
    save(out/'duration.csv',rows)


def main(out=OUT, region_masks=regions, tracks=None):
    from scripts.earth_event_atlas import endpoint
    from collect import ROOT, RUN
    endpoint(CubeSphere(217),{'physical-215':ROOT/RUN/'000.npz'},out)
    tr = load('tracks',out) if tracks is None else tracks
    d = load('fields',out)
    s = curves(tr['sea'])['sim']
    cells = tr['cells']
    w = grid(180).area[cells]/1e6
    masks = region_masks(cells)
    duration(d['z'],w,masks,out)
    with np.load(CACHE/'000.npz') as src:
        g = CubeSphere(217)
        frac = reduce_grid(np.unpackbits(src['cont'])[:g.size][equirect_nodes(g,720)],4).ravel()[cells]
    base = d['z'][0,1].copy()
    base[0,tr['key'][0]<0] = np.nan
    smoothed = base.copy()
    for i,t in enumerate(AGES[1:],1):
        ok = np.isfinite(base[i])
        smoothed[i,ok] = sample(d['frames'][i,1],tr['pos'][t,ok])
    strict = np.where(tr['surface'][AGES],base,np.nan)
    results,dates = [],[]
    for label,z,step in [('5 Myr',base,1),('10 Myr',base,2),('bilinear',smoothed,1),('same reader',strict,1)]:
        cat,since = last(z,s,step)
        for region,m in masks.items():
            q = w*(m & (d['z'][0,1,0]<=0))
            r = dict(region=region,method=label,wet=q.sum(),ocean_crust=q@(frac<.5))
            for k,key in enumerate(['sea_sufficient','land_sufficient','either','joint','always','unresolved']):
                r[key] = q@(cat==(k if k<5 else -1))
            np.testing.assert_allclose(sum(list(r.values())[-6:]),q.sum(),atol=1e-9)
            results.append(r)
            if label=='5 Myr':
                for t in AGES[:-1]:
                    dates.append(dict(region=region,older=t+5,younger=t,area=q@(since==t)))
    save(out/'present.csv',results)
    save(out/'onset.csv',dates)


if __name__=='__main__':
    main()
