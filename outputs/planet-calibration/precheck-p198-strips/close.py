"""Verify the retiring island in both directions, including the unchanged histories."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_grid.fields import nearest_nodes
from scripts import earth_forced as driver
from scripts.earth_drift import AGES, snapshot
from scripts.plate_origins import FIELDS, monitor, erosion_peak
from account import identical
from retirement import trace


D = Path('outputs/earth-motion-198-reserve')
C = Path('outputs/earth-motion-198-coupled')
A = Path('outputs/earth-motion-193')
CORRECTED = Path('outputs/earth-motion-198-conserved')


def history(root, folder='forced'):
    return [json.loads(s) for s in (root/folder/'history.jsonl').read_text().splitlines()]


def corrected(root, n):
    folder = 'complete' if root == A else 'forced'
    sim, hosts = driver.resume(root, 10, folder)
    assert not sim.carry_unread and sim.complete_host_search
    sim.carry_unread = True
    control = history(root, folder)
    a = sim.g.area
    original = sim._carry_columns
    count = []

    def carry(src, dst, ids):
        own = sim.owner[sim._forward_nodes(src)[ids]] == src.id
        if not own.any():
            return original(src, dst, ids)
        assert own.all() and src.id == 6 and dst.id == 30 and sim.t == -3.
        assert (src.mask[ids] & src.cont[ids]).all()
        assert not (sim._merge_read & src.mask & src.cont).any()
        k = nearest_nodes(sim.g, (sim.g.xyz[ids]@src.Q.T)@dst.Q)
        unique, inv = np.unique(k, return_inverse=True)
        was = dst.mask[unique] & dst.cont[unique]
        expected = {}
        for name in ('thick', 'cold', 'sed', 'rock'):
            v = a[ids]*getattr(src, name)[ids]
            expected[name] = a[unique]*getattr(dst, name)[unique]*was+np.bincount(inv, weights=v)
        gained = original(src, dst, ids)
        np.testing.assert_array_equal(np.sort(gained), unique[~was])
        assert (dst.mask[k] & dst.cont[k]).all()
        for name, values in expected.items():
            np.testing.assert_allclose(a[unique]*getattr(dst, name)[unique], values, rtol=1.e-6, atol=0.)
        print('rescued', ids, 'on', k, 'new sites', gained, 'thickness', dst.thick[k], 'sed', dst.sed[k])
        count.extend(ids)
        return gained

    final = []
    with patch.object(sim, '_carry_columns', carry):
        for departure in range(10, 0, -1):
            v = np.array([sim.continental_volume(), sim.continental_sediment_volume()])/1.e9
            hosts, stats = driver.drive(sim, hosts, root/'stages', departure)
            delta = np.array([stats['crust_delta_km3'], stats['sediment_delta_km3']])
            assert (abs(delta) <= v*1.e-6).all()
            assert stats.pop('unread_carried') == (n if departure == 3 else 0)
            state = sim.state()
            age = departure-1
            row = dict(**monitor(sim, state), sea=float(state['sea_level_m']), **stats, **erosion_peak(sim, state))
            assert row['peak'] <= 8850. and row['minimum'] > 0.
            if age >= 3 or not n:
                assert row == control[250-age], age
                if age in AGES:
                    with np.load(root/folder/f'{age:03}.npz') as saved:
                        for key in FIELDS:
                            np.testing.assert_array_equal(state[key], saved[key])
            else:
                print('age, transfer km³, peak, minimum, mismatch', age, delta, row['peak'],
                      row['minimum'], stats['mismatch_pct'])
            final.append(row)
    assert len(count) == n
    print(root.name, 'verified corrected steps', len(final), 'carried', n)
    return final


def unmarked(rows):
    return [{k: v for k, v in r.items() if k != 'unread_carried'} for r in rows]


def complete():
    for name in ('initial.json', 'historical/seed0/history.json'):
        a, b = [json.loads((root/name).read_text()) for root in (D, CORRECTED)]
        for key in ('params_effective', 'changes'):
            assert a[key] == b[key]
        if 'series' in a:
            assert a['series'] == b['series'] and len(a['series']) == 251
            assert a.get('margin_budget') == b.get('margin_budget')
    roots = (D, CORRECTED)
    for name in ('initial.npz', 'relief.npz'):
        identical([p/name for p in roots])
    for age in range(240, 0, -1):
        identical([p/f'stages/{age:03}.npz' for p in roots])
    for age in AGES:
        identical([snapshot(p/'historical', 0, age) for p in roots])
        if age >= 3:
            identical([p/f'forced/{age:03}.npz' for p in roots])
    old, new = map(history, roots)
    assert len(old) == len(new) == 251
    assert old[:-3] == unmarked(new[:-3])
    assert all(r['complete_host_search'] for r in new[11:])
    assert [(1-r['t'], r['unread_carried']) for r in new[11:] if r['unread_carried']] == [(3, 2)]
    assert max(r['peak'] for r in new) <= 8850. and min(r['minimum'] for r in new) > 0.
    delta = np.array([[abs(r[k]) for k in ('crust_delta_km3', 'sediment_delta_km3')] for r in new[11:]])
    assert delta.max() < 1.  # under 1 km³ per step, even including rounding
    change = np.mean([a['mismatch_pct']-b['mismatch_pct'] for a, b in zip(new[11:], old[11:])])
    assert change <= .5
    print('complete free and guided prefix match, all stages, max and summed absolute km³',
          delta.max(0), delta.sum(0), 'change in mismatch', change)
    driver.verify(CORRECTED, 'forced', 10)
    assert corrected(D, 2) == unmarked(new[-10:])
    print('full corrected history matches independent interval')


if __name__ == '__main__':
    if sys.argv[1:] == ['full']:
        complete()
    else:
        for root, count in ((D, 2), (C, 1), (A, 0)):
            trace(root, 'complete' if root == A else 'forced')
            corrected(root, count)
