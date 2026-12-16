"""Rank paired changes in ground height on the model datum. Keep subthreshold maxima visible."""
from pathlib import Path
import sys
import numpy as np

from sites229 import inputs, OUT, ARMS
from measure228 import curves, SRC, sea_change
from planet_reviews.geography import wmedian
from scripts.earth_event_atlas import save
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p224-lowering'))
from events224 import descents


def interval(arm,tr,name,k,w,o,y):
    keep = k&(tr['key'][o]>=0)&(tr['key'][y]>=0)
    weights = w[keep]
    d = tr['ground'][y,keep]-tr['ground'][o,keep]
    def mean(v,q=None):
        return np.average(v,weights=weights) if q is None else (
            np.average(v[q],weights=weights[q]) if q.any() else None)
    sea = tr['sea'][y]-tr['sea'][o]
    exact = tr['exact'][o,keep]&tr['exact'][y,keep]
    strict = exact&(tr['key'][o,keep]==tr['key'][y,keep])
    before = tr['ground'][o,keep]-tr['sea'][o]
    after = tr['ground'][y,keep]-tr['sea'][y]
    return dict(arm=arm,region=name,older=o,younger=y,sites=len(d),coverage=100*weights.sum()/w[k].sum(),
                ground=mean(d),median=wmedian(d,weights),falling=100*mean(d<0),sea=sea,
                start=mean(before),end=mean(after),wet_before=100*mean(before<=0),wet_after=100*mean(after<=0),
                exact_pct=100*mean(exact),exact_ground=mean(d,exact),
                same_pct=100*mean(strict),same_ground=mean(d,strict))


def winner(rows):
    qualified = [r for r in rows if r['ground']<=-50 and r['falling']>50]
    return dict(min(qualified or rows,key=lambda r:r['ground']),qualified=bool(qualified))


def scan(a,tracks,masks):
    w = a['area']
    full = np.logical_and.reduce([tr['key'][250]>=0 for tr in tracks.values()])
    windows,selected = [],[]
    for name,k in masks.items():
        for arm,tr in tracks.items():
            def read(o,y,mask=k):
                return interval(arm,tr,name,mask,w,o,y)
            def select(label,rows):
                row = winner(rows)
                row['kind'] = label
                if label.startswith(('fixed','episode')):
                    row['coverage'] = 100*w[k&full].sum()/w[k].sum()
                other = tracks[ARMS[1-ARMS.index(arm)]]
                o,y = row['older'],row['younger']
                mask = k&full if label.startswith('fixed') or label.startswith('episode') else k
                both = mask&(tr['key'][o]>=0)&(other['key'][o]>=0)
                row['paired_sites'] = int(both.sum())
                for key,data in tracks.items():
                    row[key] = np.average(data['ground'][y,both]-data['ground'][o,both],weights=w[both])
                selected.append(row)
            for span in (5,1):
                rows = [read(y+span,y) for y in range(251-span)]
                windows.extend(rows)
                select(str(span)+' Myr',rows)
            fixed = k&full
            select('fixed 5',[read(y+5,y,fixed) for y in range(246)])
            h = np.average(tr['ground'][:,fixed],axis=1,weights=w[fixed])
            for rev in (25,50,100):
                events = [read(o,y,fixed) for o,y in descents(h,rev)]
                if events:
                    select(f'episode {rev}',events)
    save(OUT/'windows.csv',windows)
    save(OUT/'selected.csv',selected)
    return selected


def reference(a):
    ids = a['site']-1
    with np.load(SRC/'paired.npz') as p:
        np.testing.assert_array_equal(p['cells'][ids],a['cells'])
        # 'dates' labels the separate categorical atlas. The height series is indexed by 5 Myr.
        assert p['z'].shape[2]==51
        np.testing.assert_array_equal(p['z'][0,0,0,ids],a['height'])
        return p['z'][:,0,:,:][:,:,ids]


def compare(a,tracks,masks):
    earth = reference(a)
    levels = curves()['Haq']
    rows = []
    w = a['area']
    for region,k in masks.items():
        for t in range(0,251,5):
            keep = k&np.logical_and.reduce([tr['key'][t]>=0 for tr in tracks.values()])
            keep &= np.isfinite(earth[0,t//5])
            def mean(v):
                return np.average(v[keep],weights=w[keep])
            row = dict(region=region,age=t,sites=int(keep.sum()),area=w[keep].sum())
            for name,(raw,marine) in [('earth',earth[:,t//5])]+[
                    (arm,(tr['raw'][t],tr['marine'][t])) for arm,tr in tracks.items()]:
                row[name+'_raw'] = mean(raw)
                row[name+'_marine'] = mean(marine)
                row[name+'_raw_wet'] = 100*mean(raw<=0)
                row[name+'_marine_wet'] = 100*mean(marine<=0)
            rows.append(row)
    save(OUT/'maps.csv',rows)
    pairs = []
    for region,k in masks.items():
        for o,y in [(145,140),(200,195),(125,120),(120,115),(125,115),(110,105),(105,100),
                    (100,95),(140,75),(190,130),(120,70),(125,90),(220,190),(75,0),(140,0)]:
            d = earth[0,y//5]-earth[0,o//5]
            keep = k&np.isfinite(d)&np.logical_and.reduce([tr['key'][o]>=0 for tr in tracks.values()])
            def mean(v):
                return np.average(v[keep],weights=w[keep])
            sea = sea_change(levels,o,y)
            row = dict(region=region,older=o,younger=y,sites=int(keep.sum()),earth_relative=mean(d),
                       Haq=sea,earth_ground=None if sea is None else mean(d)+sea)
            for arm,tr in tracks.items():
                row[arm] = mean(tr['ground'][y]-tr['ground'][o])
                row[arm+'_sea'] = tr['sea'][y]-tr['sea'][o]
                row[arm+'_map'] = mean(tr['raw'][y]-tr['raw'][o])+row[arm+'_sea']
            pairs.append(row)
    save(OUT/'reference.csv',pairs)


if __name__=='__main__':
    data = inputs()
    scan(*data)
    compare(*data)
