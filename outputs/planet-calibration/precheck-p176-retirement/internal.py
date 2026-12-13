"""Audit first-pass continental debits before spreading and strain corrections."""
from unittest.mock import patch
import numpy as np
from scripts import earth_forced as driver
from restart import verify


def audit():
    old = driver.transfer
    keys = {}
    total = shared = 0.
    def assign(s, *args):
        hosts, stats = old(s, *args)
        keys.clear()
        keys.update({p.id: k for k, p in hosts.items()})
        keys.update(s.remnants)
        if '_spread_collision' in vars(s):
            return hosts, stats
        spread = s._spread_collision
        update = s._update_rasters
        def trace(*args, **kw):
            previous = [p.under.copy() for p in s.plates]
            debit = s.ledger['collision_out']
            def measure(volume):
                nonlocal total, shared
                local = same = 0.
                motion = np.array([keys[p.id] for p in s.plates])
                for k, p in enumerate(s.plates):
                    gone = p.mask & (p.under > previous[k]) & (p.under > s.p['hidden_steps'])
                    if s.p['isolated_hidden'] == 'keep' and gone.any():
                        nb = s.g.nbr
                        gone &= ~np.where(nb >= 0, (p.mask & ~gone)[nb], True).all(1)
                    j = np.flatnonzero(gone & p.cont)
                    if not j.size:
                        continue
                    w = s._forward_nodes(p)[j]
                    sel = s.world['cont'][w]
                    v = s.g.area[j]*p.thick[j]
                    local += v[sel].sum()
                    same += v[sel & (motion[s.owner_slot[w]] == motion[k])].sum()
                np.testing.assert_allclose(local, debit-s.ledger['collision_out'], rtol=1e-10)
                total += local
                shared += same
                print(s.t, round(same/1e9), round(local/1e9))
                return spread(volume)
            s._spread_collision = measure
            return update(*args, **kw)
        s._update_rasters = trace
        return hosts, stats
    with patch.object(driver, 'transfer', assign):
        verify(20)
    print('shared and total km3, percent', shared/1e9, total/1e9, 100*shared/total)


if __name__ == '__main__':
    audit()
