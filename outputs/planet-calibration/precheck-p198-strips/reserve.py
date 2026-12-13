"""Independently reconstruct all proposed strip debits before and after the donor floor."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import copy
import math
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_tectonics.lithosphere import stretched_age
from planet_tectonics.params import BACKARC_PROFILE_KM, BACKARC_PROFILE_W
import frozen


def duplicate(sim, rule):
    new = copy.copy(sim)
    new.p = dict(sim.p, backarc_strip=rule)
    new.world = dict(sim.world, therm=sim.world['therm'].copy())
    new.therm_changed = sim.therm_changed.copy()
    new.margin_budget = sim.margin_budget.copy()
    new.erosion_totals = sim.erosion_totals.copy()
    if hasattr(sim, 'backarc_rng'):
        new.backarc_rng = copy.deepcopy(sim.backarc_rng)
    return new


def compare(sim, rows, near, d, thick, remaining):
    assert sim.p['backarc_strip'] == 'any'
    old, new = duplicate(sim, 'breakup'), duplicate(sim, 'reserve')
    thermo = sim.world['therm'].copy()
    initial_changed = sim.therm_changed.copy()
    prior = sim.erosion_totals.copy()
    before, baseline, revised = [frozen.EXTEND(q, near, d, thick, remaining) for q in (sim, old, new)]
    for other in (old, new):
        assert hasattr(sim, 'backarc_rng') == hasattr(other, 'backarc_rng')
        if hasattr(sim, 'backarc_rng'):
            assert sim.backarc_rng.bit_generator.state == other.backarc_rng.bit_generator.state
        for k in ('backarc_expected_m2', 'backarc_capped_steps'):
            assert sim.erosion_totals.get(k) == other.erosion_totals.get(k)

    floor, area = sim.p['breakup_thick_m'], sim.g.area
    edges = np.array(BACKARC_PROFILE_KM)*1.e3
    fractions = np.asarray(BACKARC_PROFILE_W)
    groups = defaultdict(list)
    out = np.zeros_like(before)
    basis = thick.copy()
    expected = {}
    active = np.flatnonzero((near >= 0) & sim.world['cont'] & (thick > floor))
    for i, f, v in sim.backarc_steps:
        k = sim.owner_slot[i]
        j = sim._claim_idx[k, f]
        groups[(k, j)].append(i)
        donors = active[(near[active] == i) & (sim.owner[active] == sim.owner[i])]
        pos = np.searchsorted(edges, d[donors], side='right')-1
        valid = (pos >= 0) & (pos < len(fractions))
        donors, weight = donors[valid], fractions[pos[valid]]
        strain = area[f]*weight/math.fsum(area[donors]*weight)
        available = remaining[donors]
        original = thick[donors]
        first = np.minimum(-original*np.expm1(-strain), original-floor)
        redo = first > available-floor
        basis[donors[redo]] = available[redo]
        column = basis[donors]
        debit = np.maximum(0., np.minimum(-column*np.expm1(-strain), column-floor))
        out[donors] = -debit
        expected[i] = math.fsum(debit*area[donors])
    reject, heights = set(), []
    for (_, j), keys in groups.items():
        h = math.fsum(expected[i] for i in keys)/area[j]
        if h < floor:
            reject.update(keys)
            heights.append(h)
    out[np.isin(near, list(reject))] = 0.
    planned = [(i, f, expected[i]) for i, f, _ in sim.backarc_steps if i not in reject and expected[i] > 0.]
    assert [(i, f) for i, f, _ in planned] == [(i, f) for i, f, _ in new.backarc_steps]
    np.testing.assert_allclose([v for _, _, v in new.backarc_steps], [v for _, _, v in planned], rtol=1.e-9, atol=1.e-2)
    np.testing.assert_allclose(out, revised, atol=1.e-7, rtol=1.e-11)
    assert len(new.backarc_steps) <= len(old.backarc_steps)
    bad = (baseline < 0.) & (remaining+baseline < floor-1.e-6)
    if not bad.any():
        np.testing.assert_array_equal(baseline, revised)
        assert old.backarc_steps == new.backarc_steps
    thin = revised < 0.
    assert np.all((remaining+revised)[thin] >= floor-1.e-6)
    np.testing.assert_array_equal(new.therm_changed, initial_changed | thin)
    if thin.any():
        age = stretched_age(sim.t-thermo[thin], (basis[thin]+out[thin])/basis[thin], sim.p)
        thermo[thin] = sim.t-age
    np.testing.assert_allclose(new.world['therm'], thermo, rtol=0., atol=1.e-6)
    np.testing.assert_array_equal(new.world['therm'][~thin], thermo[~thin])
    volume = math.fsum(v for _, _, v in planned)
    np.testing.assert_allclose(-revised@area, volume, rtol=1.e-9)
    for key, increment in [('backarc_steps', len(planned)), ('backarc_stretched_m3', volume),
                           ('backarc_area_m2', math.fsum(area[f] for _, f, _ in planned))]:
        np.testing.assert_allclose(new.erosion_totals.get(key, 0.), prior.get(key, 0.)+increment, rtol=1.e-12)
    balances = remaining[thin]+revised[thin]
    rows.append((int(sim.t), len(sim.backarc_steps), len(groups), len(planned), heights,
                 int(thin.sum()), int(bad.sum()), int(np.count_nonzero(np.abs(revised-baseline) > 1.e-6)),
                 float(balances.min(initial=np.inf)), len(old.backarc_steps)))
    return before


def check(cache, seed):
    with patch.object(frozen, 'observe', compare), patch.object(frozen, 'summary', summary):
        return frozen.mature(cache, seed)


def summary(rows):
    print('proposed, grouped, B, D, contributing donors, floor violations on B, donor changes from B, minimum D',
          *(sum(r[k] for r in rows) for k in (1, 2, 9, 3, 5, 6, 7)), min(r[8] for r in rows), flush=True)
    return sum(r[6] for r in rows)


if __name__ == '__main__':
    if sys.argv[1] == 'earth':
        with patch.object(frozen, 'observe', compare), patch.object(frozen, 'summary', summary):
            frozen.history(Path(sys.argv[2]))
    else:
        with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
            jobs = [pool.submit(check, Path(sys.argv[1]), seed) for seed in range(1001, 1007)]
            assert sum(bool(job.result()) for job in jobs) >= 2
