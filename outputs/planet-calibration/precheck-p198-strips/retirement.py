"""Partition the inventory change of a prescribed transfer on an exact restart."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scripts import earth_forced as driver


def trace(root, folder='forced', age=3):
    original = driver.drive

    def drive(sim, hosts, stage, departure):
        if departure != age:
            return original(sim, hosts, stage, departure)
        a = sim.g.area
        merge, shares, move = sim.merge, sim._merge_shares, driver.change_host
        inventory = lambda: np.array([sim.continental_volume(), sim.continental_sediment_volume()])/1.e9
        ledger = lambda: np.array([sim.ledger.get('merge', 0.), sim.sed_ledger.get('merge', 0.)])/1.e9
        merged = np.zeros(2)
        moved = np.zeros(2)
        errors = []

        def readers(small, k, j, free, big):
            mask = small.mask & small.cont
            owned = sim.owner[sim._forward_nodes(small)] == small.id
            seen = np.bincount(j, minlength=len(a)) > 0
            print('readers', len(k), 'continental', small.cont[j].sum(), 'source grid', small.id,
                  'destination grid', big.id)
            for name, selected in [('read', mask & seen), ('own unread', mask & owned & ~seen),
                                   ('hidden unread', mask & ~owned & ~seen)]:
                ids = np.flatnonzero(selected)
                v = np.array([a[ids]@x[ids] for x in (small.thick, small.sed)])/1.e9
                print(name, ids.size, 'totals', v, 'sites', ids[:6], 'area km²', a[ids].sum()/1.e6)
                if name == 'own unread' and not (mask & seen).any():
                    errors.append(v)
            return shares(small, k, j, free, big)

        def weld(big, small):
            v, book = inventory(), ledger()
            print('merge', [(key, pl.id) for key, pl in hosts.items() if pl is small or pl is big])
            merge(big, small)
            delta = inventory()-v
            merged[:] += delta
            print('inventory delta', delta, 'ledger', ledger()-book)
            np.testing.assert_allclose(delta, ledger()-book, rtol=0, atol=1.e-5)

        def transfer(g, src, dst, nodes, target, world, **kwargs):
            def volumes():
                return np.array([sum(a[m]@getattr(pl, key)[m] for pl in [src, dst]
                                     for m in [pl.mask & pl.cont]) for key in ('thick', 'sed')])/1.e9
            v = volumes()
            result = move(g, src, dst, nodes, target, world, **kwargs)
            delta = volumes()-v
            assert (abs(delta) <= np.maximum(v*1.e-6, 1.e-7)).all()
            moved[:] += delta
            return result

        with (patch.object(sim, 'merge', weld), patch.object(sim, '_merge_shares', readers),
              patch.object(driver, 'change_host', transfer)):
            new, record = original(sim, hosts, stage, departure)
        observed = np.array([record['crust_delta_km3'], record['sediment_delta_km3']])
        print('observed', observed, 'merged', merged, 'moved', moved, 'unassigned', sum(errors), flush=True)
        np.testing.assert_allclose(observed, merged+moved, atol=1.e-4, rtol=0.)
        return new, record

    with patch.object(driver, 'drive', drive):
        driver.verify(root, folder, 10)


if __name__ == '__main__':
    for name in sys.argv[1:]:
        print(name)
        trace(Path('outputs/earth-motion-'+name), 'complete' if name == '193' else 'forced')
