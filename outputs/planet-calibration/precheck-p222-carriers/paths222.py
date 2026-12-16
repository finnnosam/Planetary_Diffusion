"""Separate gains, lost observations and actual improvements, with matched denominators."""
import csv
from unittest.mock import patch

import numpy as np
from audit222 import OUT, OLD, sample, save, load, distance, grid, CubeSphere
import compare


def reconstruct():
    cells,xyz,tr,topo,use = sample()
    g = CubeSphere(217)
    # Up to 40 Ma the new diagnostic recording must reproduce the prior branch.
    for age in range(41):
        name = f'persist/{age:03}.npz'
        with np.load(OLD/name) as a,np.load(OUT/'40'/name) as b:
            assert a.files==b.files
            for k in a:
                np.testing.assert_array_equal(a[k],b[k])
    with patch.object(compare,'OUT',OUT/'85'),patch.object(compare,'START',85):
        for mode in ['control','persist']:
            key,pos,stop,reason = compare.trace(mode,xyz,g)
            if mode=='control':
                np.testing.assert_array_equal(key,tr['key'][:151])
                np.testing.assert_allclose(pos,tr['pos'][:151],atol=1e-12)
            np.savez_compressed(OUT/'85'/(mode+'-paths.npz'),key=key,pos=pos,stop=stop,reason=reason)


def paths():
    return {name: load(mode+'-paths',folder)
            for name,mode,folder in [('control','control',OLD),('p40','persist',OLD),('p85','persist',OUT/'85')]}


def cohorts(b,v):
    return {'lost_far':(b>250)&~np.isfinite(v),'lost_close':(b<=250)&~np.isfinite(v),
            'new_far':(b<=250)&(v>250),'newly_seen_far':~np.isfinite(b)&(v>250),
            'newly_seen_close':~np.isfinite(b)&(v<=250),'recovered':(b>250)&(v<=250),
            'still_far':(b>250)&(v>250),'still_close':(b<=250)&(v<=250)}


def assess():
    cells,xyz,tr,topo,use = sample()
    w = grid(180).area[cells]/1e6
    ref = topo['xyz'][:151]
    runs = paths()
    err = {n:distance(a['pos'],ref) for n,a in runs.items()}
    rows,groups = [],[]
    for t in range(151):
        masks = {n:np.isfinite(d[t]) for n,d in err.items()}
        common = np.logical_and.reduce(list(masks.values()))
        for n,d in err.items():
            for pop,sel in [('all',masks[n]),('common',common)]:
                z = d[t]
                rows.append(dict(age=t,run=n,sample=pop,sites=sel.sum(),area=w[sel].sum(),
                                 coverage=100*w[sel].sum()/w.sum(),mean=np.average(z[sel],weights=w[sel]),
                                 far=(sel&(z>250)).sum(),far_area=w[sel&(z>250)].sum(),
                                 severe=(sel&(z>1000)).sum(),severe_area=w[sel&(z>1000)].sum()))
        for n,base in [('p40','control'),('p85','control'),('p85','p40')]:
            flags = cohorts(err[base][t],err[n][t])
            for k,m in flags.items():
                groups.append(dict(age=t,base=base,arm=n,group=k,sites=m.sum(),area=w[m].sum()))
            assert np.array_equal(np.sum(list(flags.values()),axis=0),masks[n]|masks[base])
    save(OUT/'motion.csv',rows)
    save(OUT/'groups.csv',groups)
    rows = []
    for mode in ['control','persist']:
        with (OUT/'85'/(mode+'.csv')).open() as stream:
            a = list(csv.DictReader(stream))
        assert len(a)==85
        for lo,hi in [(1,40),(41,85),(51,53),(1,85)]:
            def get(k):
                return np.array([float(r[k]) for r in a if lo<=int(r['older'])<=hi])
            rows.append(dict(mode=mode,lo=lo,hi=hi,
                             velocity=np.average(get('velocity_error'),weights=get('net_mkm2')),
                             transfer=get('transfer_mkm2').mean(),boundary=get('boundary_km').mean(),
                             peak=get('peak').max(),water_range=np.ptp(get('water'))))
    save(OUT/'driver.csv',rows)
    for r in rows:
        print(r)


if __name__=='__main__':
    reconstruct()
    assess()
