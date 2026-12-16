"""Matched displacements, same-reader sensitivities, land heights and shoreline checks."""
from pathlib import Path
import sys
import numpy as np

from trace228 import ARMS, OUT, OUTPUTS, POINTS
from maps228 import AGES, CACHE
from planet_reviews.geography import wmedian
from scripts.earth_event_atlas import save

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p226-displacement'))
from vertical226 import sea_change, curves, NAMES, SRC

SPECIAL = [(40,25),(40,10),(30,15),(30,0),(8,3),(24,19),(31,0),(42,9),(38,11),
           (250,0),(150,0),(85,0),(40,0),(25,0),(15,0),(10,0)]


def inputs():
    a = dict(np.load(POINTS))
    tracks = {arm:dict(np.load(OUT/(arm+'-tracks.npz'))) for arm in ARMS}
    reg = a['region']
    north = (89.5-a['cells']//360)>-25
    masks = {name:reg==i for i,name in enumerate(NAMES)}
    masks.update(North=(reg==0)&north,South=(reg==0)&~north)
    for tr in tracks.values():
        np.testing.assert_array_equal(a['site'],tr['site'])
        np.testing.assert_array_equal(tr['key']>=0,np.isfinite(tr['ground']))
    ids = a['site']-1
    with np.load(SRC/'paired.npz') as p:
        np.testing.assert_array_equal(p['cells'][ids],a['cells'])
        earth = p['z'][:,0,:,:][:,:,ids]
    return a,tracks,masks,earth


def mean(arr,w,mask):
    return float(np.average(arr[mask],weights=w[mask])) if mask.any() else None


def span(tracks,earth,w,masks,old,young,levels):
    assert old>young
    paired = np.logical_and.reduce([(tr['key'][old]>=0)&(tr['key'][young]>=0) for tr in tracks.values()])
    exact = np.logical_and.reduce([tr['exact'][old]&tr['exact'][young] for tr in tracks.values()])
    mapped = old%5==0 and young%5==0
    if mapped:
        reference = earth[0,young//5]-earth[0,old//5]
        paired &= np.isfinite(reference)
    results = []
    for name,k in masks.items():
        keep = paired&k
        q = keep&exact
        row = dict(region=name,older=int(old),younger=int(young),sites=int(keep.sum()),
                   coverage=100*w[keep].sum()/w[k].sum(),matched_reader_sites=int(q.sum()),
                   earth_relative=None,Miller=None,Haq=None)
        if mapped and keep.any():
            value = mean(reference,w,keep)
            row['earth_relative'] = value
            # Same overlap as pass 226. The two external histories are scenarios.
            if old<=45:
                for label,curve in levels.items():
                    row[label] = value+sea_change(curve,old,young)
        for arm,tr in tracks.items():
            delta = tr['ground'][young]-tr['ground'][old]
            sea = tr['sea'][young]-tr['sea'][old]
            raw = tr['raw'][young]-tr['raw'][old]+sea
            row[arm] = mean(delta,w,keep)
            row[arm+'_median'] = float(wmedian(delta[keep],w[keep])) if keep.any() else None
            row[arm+'_sea'] = float(sea)
            row[arm+'_exact'] = mean(delta,w,q)
            row[arm+'_map'] = mean(raw,w,keep) if mapped else None
        results.append(row)
    contrast = dict(region='North minus South',older=int(old),younger=int(young))
    n,s = results[-2:]
    for k in n:
        if k in contrast or k.endswith('_median') or k in ['sites','matched_reader_sites','coverage']:
            continue
        contrast[k] = n[k]-s[k] if n[k] is not None and s[k] is not None else None
    # A uniform sea shift cancels even outside the individual curves' coverage.
    contrast['Miller'] = contrast['Haq'] = contrast['earth_relative']
    results.append(contrast)
    for r in results:
        r['difference'] = r['continuous']-r['lagged'] if r['continuous'] is not None else None
    return results


def map_series(a,tracks,masks,earth):
    rows = []
    w = a['area']
    for t in AGES:
        paired = np.isfinite(earth[0,t//5])
        for tr in tracks.values():
            paired &= tr['key'][t]>=0
        with np.load(CACHE/f'{t:03}.npz') as f:
            modern = f['z'][:,:,a['cells']] if t==0 else None
        for i,mode in enumerate(['raw','marine']):
            h = np.array([earth[i,t//5]]+[tr[mode][t] for tr in tracks.values()])
            if t==0:
                # At the modern date compare the entire footprint, even when a predecessor is missing.
                np.testing.assert_allclose(h[:,paired],modern[i][:,paired],atol=1.e-3)
                h = modern[i]
                paired = np.ones(len(w),bool)
            for name,k in masks.items():
                m = k&paired
                row = dict(region=name,age=t,mode=mode,sites=int(m.sum()),coverage=100*w[m].sum()/w[k].sum())
                for side,z in zip(('Earth',*ARMS),h):
                    row[side] = mean(z,w,m)
                    row[side+'_mae'] = mean(abs(z-h[0]),w,m)
                    row[side+'_wet_pct'] = mean(100.*(z<=0),w,m)
                rows.append(row)
    return rows


def jumps(a,tracks,masks):
    rows = []
    for name,k in masks.items():
        for old,young in [(250,0),(85,0),(41,0),(40,25),(30,15)]:
            d,e = [np.diff(-tr['ground'][young:old+1],axis=0) for tr in tracks.values()]
            live = np.isfinite(d+e)&k
            exact = np.logical_and.reduce([tr['exact'][young:old]&tr['exact'][young+1:old+1]
                                           for tr in tracks.values()])
            for label,q in [('all',live),('exact',live&exact)]:
                u,v = d[q],e[q]
                rows.append(dict(region=name,older=old,younger=young,subset=label,n=int(q.sum()),
                            old_large=int((abs(u)>=100).sum()),new_large=int((abs(v)>=100).sum()),
                            removed=int(((abs(u)>=100)&(abs(v)<100)).sum()),
                            introduced=int(((abs(u)<100)&(abs(v)>=100)).sum())))
    save(OUT/'jumps.csv',rows)
    cases = []
    for site,t in [(15144,6),(12703,22),(15369,22)]:
        j = np.flatnonzero(a['site']==site).item()
        row = dict(site=site,older=t,younger=t-1)
        for arm,tr in tracks.items():
            row[arm] = tr['ground'][t-1,j]-tr['ground'][t,j]
            row[arm+'_exact'] = tr['exact'][t-1,j]&tr['exact'][t,j]
        cases.append(row)
    save(OUT/'examples.csv',cases)


def sensitivity(a,tracks,masks,earth,levels):
    """Check co-located samples and absolute site errors in the principal windows."""
    rows = []
    w = a['area']
    u,v = tracks.values()
    for old,young in [(40,25),(40,10),(30,15),(30,0),(35,30),(30,25)]:
        ref = earth[0,young//5]-earth[0,old//5]
        delta = {arm:tr['ground'][young]-tr['ground'][old] for arm,tr in tracks.items()}
        keep = np.isfinite(ref+delta['lagged']+delta['continuous'])
        same = keep.copy()
        for t in range(young,old+1):
            # Same location to within a metre throughout, irrespective of numeric plate IDs.
            same &= np.linalg.norm(u['pos'][t]-v['pos'][t],axis=1)*6371e3 < 1.
        for name,k in masks.items():
            for subset,m in [('paired',k&keep),('same_path',k&same)]:
                if not m.any():
                    continue
                row = dict(region=name,older=old,younger=young,subset=subset,sites=int(m.sum()),
                           coverage=100*w[m].sum()/w[k].sum())
                for arm,d in delta.items():
                    row[arm] = mean(d,w,m)
                    for label,curve in levels.items():
                        implied = ref+sea_change(curve,old,young)
                        row[label] = mean(implied,w,m)
                        row[arm+'_'+label+'_mae'] = mean(abs(d-implied),w,m)
                rows.append(row)
    save(OUT/'sensitivity.csv',rows)


def run():
    a,tracks,masks,earth = inputs()
    levels = curves()
    intervals = []
    pairs = sorted(set(SPECIAL+[(int(t),int(t-5)) for t in AGES[1:]]))
    for o,y in pairs:
        intervals.extend(span(tracks,earth,a['area'],masks,o,y,levels))
    save(OUT/'intervals.csv',intervals)
    save(OUT/'heights.csv',map_series(a,tracks,masks,earth))
    jumps(a,tracks,masks)
    sensitivity(a,tracks,masks,earth,levels)
    rows = []
    for t in range(251):
        u,v = tracks.values()
        same = (u['key'][t]>=0)&(v['key'][t]>=0)
        km = 12742*np.arcsin(np.clip(np.linalg.norm(u['pos'][t]-v['pos'][t],axis=-1)*.5,0,1))
        for name,k in masks.items():
            m = k&same
            rows.append(dict(region=name,age=t,lagged=int((k&(u['key'][t]>=0)).sum()),
                             continuous=int((k&(v['key'][t]>=0)).sum()),both=int(m.sum()),
                             mean_separation_km=mean(km,a['area'],m),
                             exact_readers=int((m&u['exact'][t]&v['exact'][t]).sum())))
    save(OUT/'coverage.csv',rows)


if __name__=='__main__':
    run()
