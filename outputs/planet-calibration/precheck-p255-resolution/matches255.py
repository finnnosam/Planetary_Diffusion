"""Compare source groups at the date and position of prescribed burial."""
import numpy as np
from run255 import OUT, save
from sources255 import groups
from track253 import masks
from groups248 import centroid
from path250 import load
from match244 import data, nearest, select


def compare(d,ref,tag,mask):
    # Evaluate each local pair separately. Retain unmatched mass in the denominator.
    pairs,inv = np.unique(np.stack([d['donor'][mask],d['host'][mask]],axis=1),
                          axis=0,return_inverse=True)
    mass = d['mass'][mask]
    for i in np.argsort(-np.bincount(inv,weights=mass)):
        down,over = pairs[i]
        a = np.flatnonzero(mask)[inv==i]
        ix,km = nearest(dict(pos=d['pos'][a]),ref,d['burial'][a],select(ref,(down,over)))
        take = km<=150
        j,b = a[take],ix[take]
        ratio = d['mass'][a].sum()/mass.sum()
        coverage = d['mass'][j].sum()/d['mass'][a].sum()
        row = dict(tag=tag,down=down,over=over,n=len(a),share=ratio,paired=len(j),coverage=coverage,
                   local_index=-1,ref_index=-1)
        stats = ('km','age','ref_age','speed','ref_speed','t','lon','lat','distance','floor',
                 'ref_floor','rate','ref_rate')
        if len(j):
            w = d['mass'][j]
            values = [km[take],d['age'][j],ref['age'][b],1000*d['speed'][j],1000*ref['speed'][b]]
            avgs = [np.average(v,weights=w) for v in values]
            # Largest matched individual event by supplied thermal anomaly.
            k = w.argmax()
            row.update(local_index=j[k],ref_index=b[k])
            lon,lat = centroid(d['pos'][j[k]])
            site = [d['burial'][j[k]],lon,lat,*[v[k] for v in values]]
            row.update(zip(stats,[*avgs,*site],strict=True))
        else:
            row.update(dict.fromkeys(stats,np.nan))
        yield row


if __name__=='__main__':
    d,ref = load('local'),data('earth')
    tracked = masks(d)['single']
    masks_by_name = dict(tracked=tracked,**groups(d,tracked))
    for lo,hi in ((100,125),(75,100),(0,75)):
        masks_by_name[f'{lo}_{hi-1}'] = masks_by_name['iza0']&(d['burial']>=lo)&(d['burial']<hi)
    rows = [r for tag,m in masks_by_name.items() for r in compare(d,ref,tag,m)]
    for tag in masks_by_name:
        np.testing.assert_allclose(sum(r['share'] for r in rows if r['tag']==tag),1.)
    save(OUT/'matches.csv',rows)
