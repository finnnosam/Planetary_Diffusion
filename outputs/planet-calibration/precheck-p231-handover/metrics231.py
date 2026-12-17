"""Regional and global summaries for the four completed histories."""
import csv

import numpy as np
from probe231 import OUT, SOURCE, save
from run231 import ADOPTED
from sites229 import masks
from fixed230 import OLD
from scan229 import reference
from maps230 import AGES


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def metrics():
    with np.load(OLD/'sites.npz') as sites:
        a = dict(sites)
    groups = masks(a)
    truth = reference(a)
    tracks = {}
    for name,folder in [('open',OLD),('weld',SOURCE),('retire',OUT),('shared',ADOPTED)]:
        with np.load(folder/'lagged-tracks.npz') as d:
            np.testing.assert_array_equal(d['site'],a['site'])
            tracks[name] = {key:d[key] for key in ('key','raw','marine')}
    paired = np.logical_and.reduce([v['key']>=0 for v in tracks.values()])
    history = []
    for name,mask in groups.items():
        for i,mode in enumerate(('raw','marine')):
            for arm,tr in tracks.items():
                errors = []
                for t in AGES:
                    use = mask & paired[t] & np.isfinite(truth[i,t//5])
                    w = a['area'][use]
                    predicted,reference_m = tr[mode][t,use],truth[i,t//5,use]
                    errors.append(np.average(abs(predicted-reference_m),weights=w))
                    if t == 0:
                        today = np.average(predicted,weights=w)
                        target = np.average(reference_m,weights=w)
                history.append(dict(region=name,mode=mode,arm=arm,reference=target,today=today,
                                    mae=np.mean(errors),sites250=(mask & (tr['key'][250]>=0)).sum(),
                                    paired250=(mask & paired[250]).sum(),sites=mask.sum()))
    save(ADOPTED/'regions.csv',history)
    world = []
    for arm,folder,side in [('open',SOURCE,'open'),('weld',SOURCE,'partial'),
                            ('retire',OUT,'partial'),('shared',ADOPTED,'partial')]:
        registered = [r for r in read(folder/'registered.csv') if r['arm']==side and int(r['age'])<250]
        for mode in ('raw','marine'):
            dates = [r for r in read(folder/'geography-1deg.csv')
                     if r['side']==side and r['mode']==mode and int(r['age'])<250]
            assert len(registered)==len(dates)==50
            r = dict(arm=arm,mode=mode)
            for rows,keys in [(dates,('land_pct','median_m','single_islands','enclosed')),
                              (registered,('disagree_pct','intersection_union','land_height_mae'))]:
                if rows is registered and mode=='marine':
                    continue
                for key in keys:
                    r[key] = np.mean([float(row[key]) for row in rows])
                    r[key+'_now'] = float(next(row[key] for row in rows if row['age']=='0'))
            world.append(r)
    save(ADOPTED/'world.csv',world)


if __name__ == '__main__':
    metrics()
