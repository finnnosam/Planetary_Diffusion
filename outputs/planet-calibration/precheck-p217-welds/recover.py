"""Trace the exact surface labels and distinguish complex or copied columns."""
import numpy as np

from links import MIX,SEAM,read_blocks
from replay import OUT
from collect import OUT as BASE
from tracks import trace

WELD, REUSED = 64,128


def forward(blocks, targets):
    """Label the changed columns in chronological order, allowing fan-out."""
    labels = {}
    for b in blocks:
        parents = [labels.get(int(s),s) for s in b.src]
        labels.update(zip(b.dst.tolist(),parents,strict=True))
    return np.array([labels.get(int(t),t) for t in targets],dtype=np.int64)


def recover(g,age,d,key,old,row):
    blocks,removed = read_blocks(g,age,d)
    f = row['ancestry']
    touched = np.isin(old,d['weld'])
    f[touched] |= WELD
    f[np.isin(key,removed)] |= REUSED
    expected = forward(blocks,old[touched])
    for b in reversed(blocks):
        b.reverse(old,f)
    np.testing.assert_array_equal(expected,old[touched])
    # A deletion followed by a refill at the same integer address cannot
    # carry the removed column. Never continue through it, even for a weld.
    return (f & REUSED)==0


def history(tr):
    # Index by age reached, not the younger date that stores the operation.
    f = np.zeros_like(tr['ancestry'])
    f[1:] = np.bitwise_or.accumulate(tr['ancestry'][:-1],axis=0)
    return f


def verify(tr):
    f = history(tr)
    assert not ((tr['key'][:-1]<0)&(tr['key'][1:]>=0)).any()
    with np.load(BASE/'tracks.npz') as old:
        prev = old['key']
        existing = (prev>=0) & ((f & REUSED)==0)
        np.testing.assert_array_equal(prev[existing],tr['key'][existing])
        for name in ['host','pos','virtual','anchored','hidden','surface']:
            np.testing.assert_array_equal(old[name][existing],tr[name][existing])
        assert np.all((prev>=0)|(tr['key']<0)|(f&WELD!=0))
        print('Prior path samples checked',existing.sum(),
              'reused stops on former tracks',((prev>=0)&(~existing)).any(0).sum())
    print('At 150 Ma',np.sum(tr['key'][150]>=0),'surface tracks,',
          np.sum((tr['key'][150]>=0)&((f[150]&(MIX|SEAM))==0)),'single-source')


if __name__=='__main__':
    trace(resolve=recover,out=OUT)
    with np.load(OUT/'tracks.npz') as data:
        verify(dict(data))
