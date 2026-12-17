"""Compare the stock fresh driver and restored transitions to the recorded run."""
from unittest.mock import patch
import sys
import numpy as np

from run240 import OUT, prior, win, forced, ROOT, ocean_area
from compare237 import read


def verify(t):
    path = OUT/'incoming-250'
    records = {r['age']:r for r in read(path/'replay-250.jsonl')}
    short = None
    with patch.object(forced,'_restore_driver',prior.initializer):
        if t==250:
            s,hosts,short = win.start(ROOT)
            s.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(s)
        else:
            s,hosts = forced.resume(ROOT,t,path)
            assert win.digest(s.state())==records[t]['digest']
    assert s.crossing_rule=='incoming' and ocean_area.claim_rule(s)=='footprint'
    for age in range(t-1,t-6,-1):
        hosts,_ = win.advance(s,hosts,short,age+1,ROOT)
        r = records[age]
        assert win.digest(s.state())==r['digest']
        assert s.slab_supply==r['supply']
        for k,v in prior.diagnostics(s).items():
            np.testing.assert_allclose(v,r[k],rtol=1.e-12)
        np.testing.assert_allclose(s.consumed_pending.sum(),s.slab_supply['removed_m2'],rtol=1.e-12)
    print('Verified five steps from',t)


if __name__=='__main__':
    for t in map(int,sys.argv[1:]):
        verify(t)
