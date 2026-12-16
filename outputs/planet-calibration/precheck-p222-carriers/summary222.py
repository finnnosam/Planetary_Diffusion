"""Cross-check shared history and distinguish failures in each replay window."""
from collections import Counter

import numpy as np
from audit222 import OUT, OLD, ROOT, win, sample, load, save, distance
from paths222 import paths, cohorts


def main():
    for t in range(1,86):
        name = f'stages/{t:03}.npz'
        with np.load(ROOT/name) as a, np.load(win.ROOT/name) as b:
            assert set(a.files)==set(b.files)
            for field in a:
                np.testing.assert_array_equal(a[field],b[field])
    _,_,_,topo,use = sample()
    a = paths()
    err = {k:distance(v['pos'],topo['xyz'][:151])[-1] for k,v in a.items()}
    st = load('stages',OLD)
    m = use[np.isin(st['defect'].argmax(0),[50,51,52]) & (err['control'][use]>250)]
    assert len(m)==107
    cluster = []
    for name,z in err.items():
        d = z[m]
        cluster.append(dict(run=name,sites=len(d),retained=np.isfinite(d).sum(),close=(d<=250).sum(),
                            far=(d>250).sum(),severe=(d>1000).sum()))
    save(OUT/'cluster.csv',cluster)
    baseline = load('control-events',OUT)
    details,stops = [],[]
    for name,t in [('p40',40),('p85',85)]:
        block = load(name+'-events',OUT)
        j = block['site']-1
        old,new = a['control']['key'][t],a[name]['key'][t]
        same = (old==new)&(old>=0)
        np.testing.assert_allclose(err[name][same],err['control'][same],atol=1e-8)
        for label,mask in cohorts(err['control'],err[name]).items():
            take = mask[j]
            assert take.sum()==mask.sum()
            def count(field,x):
                return np.any(block[field][:t,take]==x,axis=0).sum()
            details.append(dict(run=name,group=label,sites=take.sum(),same_at_start=same[mask].sum(),
                                full=count('attempt',2),contested=count('attempt',3),buried=count('buried',1),
                                ocean=count('cont',0),over1000=(err[name][mask]>1000).sum()))
            if label.startswith('lost'):
                events,which = block,take
            elif label.startswith('newly_seen'):
                events,which = baseline,mask
            else:
                continue
            for (reason,inside),n in sorted(Counter(zip(events['cause'][which],events['stop'][which]<=t)).items()):
                stops.append(dict(run=name,group=label,missing_in='control' if events is baseline else name,
                                  reason=reason,in_window=int(inside),sites=n))
    save(OUT/'window.csv',details)
    save(OUT/'stops.csv',stops)


if __name__=='__main__':
    main()
