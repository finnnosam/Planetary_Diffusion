"""Compare new and old samples on identical weights. Publish only single-source paths."""
import numpy as np

from recover import BASE, OUT, WELD, REUSED, MIX, SEAM, history
from links import SPLIT
from measure import AGES, curves, distance, events, grid, load, maps, moving, pct, regions, save, wmedian
import persistence
import report

# Modern boxes, all dry atlas sites. Retain the pass 216 lowland selections too.
BOXES = {'Iberia':(-10,3,37,43),'East China':(105,121,25,40),'India':(72,85,12,25),
         'Siberia':(80,150,52,70),'Antarctica':(-180,180,-90,-65)}


def selections(cells):
    x,y = cells%360-179.5,89.5-cells//360
    more = {k:(x>=a)&(x<b)&(y>=c)&(y<d) for k,(a,b,c,d) in BOXES.items()}
    return {**regions(cells),**more}


def strict(tr,f):
    """Remove mixed, stacked and seam-derived histories from all primary metrics."""
    reject = f & (MIX|SEAM) != 0
    for name in ('key','host','pos','virtual','anchored','surface','hidden'):
        tr[name][reject] = -1 if name in ('key','host') else False if name in ('surface','hidden') else np.nan
    tr['weld'] = (tr['key']>=0) & (tr['ancestry']&(MIX|SEAM)!=0)
    tr['jump'][:-1][reject[1:]] = np.nan
    tr['moved'][reject] = False


def summary(tr,topo,f,prior,w,masks):
    rows = []
    within = np.ones(len(w),bool)
    for t in range(251):
        err = distance(topo['xyz'][t],tr['pos'][t])
        shift = distance(tr['virtual'][t],tr['pos'][t])
        reference = np.isfinite(topo['xyz'][t,:,0])
        old = reference & (prior[t]>=0)
        all_paths = reference & np.isfinite(err)
        single = all_paths & (f[t]&(MIX|SEAM)==0)
        new = single & ~old
        within &= single & (err<=250)
        for region,m in masks.items():
            wt = w*m
            row = dict(region=region,age=t,area=wt.sum(),previous=pct(old,wt),
                       single=pct(single,wt),surface=pct(all_paths,wt),reference=pct(reference,wt),
                       within250=pct(single & (err<=250),wt),always_within250=pct(within,wt),
                       model_only=pct(tr['key'][t]>=0,wt),gained_mkm2=wt@new,
                       missing_reference_mkm2=wt@~reference,
                       stopped_mkm2=wt@(reference&~all_paths),
                       excluded_mkm2=wt@(all_paths&~single),
                       lost_mkm2=wt@(old&~single),points=int((single&m).sum()),
                       reused_mkm2=wt@(old & (f[t]&REUSED!=0)))
            for k,group in [('old',old&single),('added',new),('all',single)]:
                take = group&m
                a = w[take]
                row[k+'_median_km'] = wmedian(err[take],a) if a.size else np.nan
                row[k+'_over250_pct'] = pct(err[take]>250,a)
                if k=='added':
                    far = take & (err>250)
                    rot = distance(topo['xyz'][t,far],tr['virtual'][t,far])
                    row['far_added_rotation_over250_pct'] = pct(rot>250,w[far])
                    row['far_added_deformed_pct'] = pct(topo['deform'][:t+1,far].any(0),w[far])
                row[k+'_under50_pct'] = pct(err[take]<=50,a)
                row[k+'_max_remap_km'] = shift[take].max(initial=0.) if a.size else np.nan
            rows.append(row)
    save(OUT/'coverage.csv',rows)


def main():
    tr,topo = load('tracks',OUT),load('topology')
    with np.load(BASE/'tracks.npz') as old:
        prior = old['key']
        np.testing.assert_array_equal(old['cells'],tr['cells'])
    cells = tr['cells']
    np.testing.assert_array_equal(cells,topo['cells'])
    w = grid(180).area[cells]/1e6
    masks = selections(cells)
    f = history(tr)
    summary(tr,topo,f,prior,w,masks)
    crossings = []
    for t in range(250):
        used = (tr['ancestry'][t]&WELD!=0) & (f[t+1]&(MIX|SEAM)==0) & (tr['key'][t+1]>=0)
        if not used.any():
            continue
        jump = tr['jump'][t,used]
        crossings.append(dict(older=t+1,younger=t,points=int(used.sum()),area=w[used].sum(),
                              split_area=w[used & (tr['ancestry'][t]&SPLIT!=0)].sum(),
                              median_jump_km=wmedian(jump,w[used]),max_jump_km=jump.max()))
    save(OUT/'crossings.csv',crossings)
    strict(tr,f)
    quality = ((f&WELD!=0)&(tr['key']>=0)).astype(int)
    quality += 2*(f&MIX!=0)+4*(f&SEAM!=0)+8*(f&REUSED!=0)+16*(prior>=0)
    for t in AGES:
        quality[t] += 32*(distance(tr['pos'][t],topo['xyz'][t])>250)
    vals = maps(tr,load('atlas'),OUT)
    s = curves(tr['sea'])
    save(OUT/'sea.csv',[dict(age=t,**{k:v[i] for k,v in s.items()}) for i,t in enumerate(AGES)])
    moving(tr,topo,vals,w,masks,OUT)
    events(vals[0],s,w,masks,tr,OUT)
    persistence.main(OUT,selections,tr)
    report.build(OUT,selections,tr,quality)


if __name__=='__main__':
    main()
