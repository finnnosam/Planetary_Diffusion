"""Partial dated observations are used only where supported by complete rotations."""
import numpy as np
from run257 import Pair,OUT,L,save,masks,R
from sites257 import motion
from path250 import Path,rotations


def prepare():
    exp = Pair('local',48,1,L)
    d = exp.d
    e = exp.e
    change = {k:d[k].copy() for k in ('donor','host')}
    known,_,_ = motion(d,change)
    stages = OUT/'stages.npz'
    rotations(change['host'],stages)
    path = Path('local','both',dict(d,**change),np.zeros(len(e.enter),bool),stages=stages)
    # When the matched host retires, use the same fallback as in the baseline.
    host = np.where(path.missing,d['host'],change['host'])
    clean = Path('local','both',dict(d,host=host),np.zeros(len(e.enter),bool),stages=stages)
    assert not clean.missing.any()
    np.testing.assert_array_equal(e.enter,clean.enter)
    same = host==d['host']
    np.testing.assert_array_equal(clean.cross[same],e.cross[same])
    shift = 2*R/1000*np.arcsin(np.linalg.norm(clean.cross-e.cross,axis=1)/2)
    rows = []
    for name,take in zip(('peak','other','rest','all'),[*masks(d),np.ones(len(known),bool)]):
        take &= e.enter>=0
        w = d['mass']*take
        def share(v):
            return w[v].sum()/w.sum()
        rows.append(dict(group=name,total=take.sum(),coverage=share(known),
                         attempted=share(change['host']!=d['host']),fallback=share(path.missing),
                         changed=share(~same),km=np.average(shift,weights=w)))
    save(OUT/'hosts.csv',rows)
    np.savez(OUT/'observations.npz',rotation=host,known=known,**change)


def corrected(exp,classification):
    with np.load(OUT/'observations.npz') as f:
        d = exp.d
        e = Path('local','both',dict(d,host=f['rotation']),np.zeros(len(d['host']),bool),
                 stages=OUT/'stages.npz')
        assert not e.missing.any()
        e.bins = exp.g.bin(e.cross)
        if classification:
            d = dict(d,donor=f['donor'],host=f['host'])
    return e,d


if __name__=='__main__':
    prepare()
