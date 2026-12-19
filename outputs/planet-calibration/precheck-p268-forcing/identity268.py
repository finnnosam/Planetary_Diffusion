"""Join the labelled pass 248 Müller samples to the unlabelled older deposits."""
import numpy as np
from history268 import OUT,CODES,supply


def identity(d):
    donor = d['donor'].astype(np.int64)
    host = d['host'].astype(np.int64)
    old = d['burial']>=250
    assert (donor[old]==-1).all() and (host[old]==-1).all()
    with np.load(OUT.parent/'earth-inheritance-248/prior.npz') as f:
        prior = dict(f)
    def key(data,idx):
        return np.column_stack([data[k][idx] for k in ('pos','direction','speed','mass')])
    def order(a):
        return np.lexsort(a.round(10).T[::-1])
    for t in range(255,501,5):
        take = np.flatnonzero((prior['stage']==t)&(prior['mass']>0))
        a = key(prior,take)
        j = np.flatnonzero(d['burial']==t-1)
        perm = order(a)[np.argsort(order(key(d,j)))]
        # Indistinguishable deposits must have identical labels.
        labels = np.column_stack([prior[k][take] for k in ('donor','host')])
        _,inv = np.unique(a.round(10),axis=0,return_inverse=True)
        if len(np.unique(inv))!=len(a):
            for group in np.flatnonzero(np.bincount(inv)>1):
                assert len(np.unique(labels[inv==group],axis=0))==1
        for epoch in range(t-1,t-6,-1):
            idx = np.flatnonzero(d['burial']==epoch)
            np.testing.assert_allclose(key(d,idx),a[perm],rtol=1.e-10,atol=1.e-12)
            donor[idx],host[idx] = labels[perm].T
    assert (donor[old]>=0).all() and (host[old]>=0).all()
    assert (abs(host)<1000000).all()
    return donor,host


if __name__=='__main__':
    for code in CODES:
        d = supply(code,500)
        a,b = identity(d)
        idx = d['burial']>=250
        print(code,idx.sum(),len(np.unique(np.column_stack([a[idx],b[idx]]),axis=0)))
