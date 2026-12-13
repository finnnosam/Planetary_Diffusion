"""Run the previous strip rule, checking the proposed result independently at each step."""
import copy
from collections import defaultdict
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics.plates import PlateSim, PARAMS
from scripts import earth_forced, plate_checkpoint
from scripts.preview_branch import check, digest
from measure import BASE

EXTEND = PlateSim._backarc_extension


def observe(sim, rows, near, d, thick, remaining):
    assert sim.p['backarc_strip'] == 'any'
    shadow = copy.copy(sim)
    shadow.p = dict(sim.p, backarc_strip='breakup')
    shadow.erosion_totals = sim.erosion_totals.copy()
    shadow.margin_budget = sim.margin_budget.copy()
    shadow.therm_changed = sim.therm_changed.copy()
    shadow.world = dict(sim.world, therm=sim.world['therm'].copy())
    if hasattr(sim, 'backarc_rng'):
        shadow.backarc_rng = copy.deepcopy(sim.backarc_rng)
    thermo = sim.world['therm'].copy()
    changed = sim.therm_changed.copy()
    prior = sim.erosion_totals.copy()
    baseline = EXTEND(sim, near, d, thick, remaining)
    revised = EXTEND(shadow, near, d, thick, remaining)
    assert hasattr(sim, 'backarc_rng') == hasattr(shadow, 'backarc_rng')
    if hasattr(sim, 'backarc_rng'):
        assert sim.backarc_rng.bit_generator.state == shadow.backarc_rng.bit_generator.state
    groups = defaultdict(list)
    for i, f, v in sim.backarc_steps:
        slot = sim.owner_slot[i]
        j = sim._claim_idx[slot, f]
        groups[(slot, j)].append((i, f, v))
    reject = set()
    heights = []
    for (_, j), seq in groups.items():
        h = sum(v for _, _, v in seq)/sim.g.area[j]
        if h < sim.p['breakup_thick_m']:
            heights.append(float(h))
            reject.update(i for i, _, _ in seq)
    expected = [item for item in sim.backarc_steps if item[0] not in reject]
    assert expected == shadow.backarc_steps
    blocked = np.isin(near, list(reject))
    np.testing.assert_array_equal(np.where(blocked, 0., baseline), revised)
    np.testing.assert_array_equal(np.where(blocked, thermo, sim.world['therm']), shadow.world['therm'])
    np.testing.assert_array_equal(np.where(blocked, changed, sim.therm_changed), shadow.therm_changed)
    for k in ('backarc_expected_m2', 'backarc_capped_steps'):
        assert sim.erosion_totals.get(k) == shadow.erosion_totals.get(k)
    volumes = [v for _, _, v in expected]
    np.testing.assert_allclose(-revised@sim.g.area, sum(volumes), rtol=1.e-9, atol=0.)
    for key, delta in [('backarc_steps', len(expected)), ('backarc_stretched_m3', sum(volumes)),
                       ('backarc_area_m2', sum(sim.g.area[f] for _, f, _ in expected))]:
        np.testing.assert_allclose(shadow.erosion_totals.get(key, 0.), prior.get(key, 0.)+delta, rtol=1.e-12)
    assert shadow.margin_budget.get('backarc_unfunded_sites', 0)-sim.margin_budget.get('backarc_unfunded_sites', 0) == len(heights)
    donors = revised < 0
    result = remaining[donors]+revised[donors]
    floor = sim.p['breakup_thick_m']
    below = (result < floor-1.e-6)
    rows.append((int(sim.t), len(sim.backarc_steps), len(groups), len(expected), heights,
                 int(donors.sum()), int((below & (remaining[donors] >= floor)).sum()),
                 int((remaining[donors] < floor).sum()), float(result.min(initial=np.inf))))
    return baseline


def summary(rows):
    reject = [h for r in rows for h in r[4]]
    print('steps, proposed, sites, accepted', len(rows), *(sum(r[k] for r in rows) for k in (1, 2, 3)),
          'reject sites, min m, max m, below one metre', len(reject), min(reject, default=None),
          max(reject, default=None), sum(h < 1. for h in reject), flush=True)
    print('donors, below after, below before, min', *(sum(r[k] for r in rows) for k in (5, 6, 7)),
          min(r[8] for r in rows), flush=True)
    return len(reject)


def mature(cache, seed):
    src = BASE/f'seed{seed}/snapshots'
    file = cache/f'seed{seed}.npz'
    assert json.loads((cache/'verified.json').read_text())['source'] == str(BASE.resolve())
    assert digest(file) == json.loads((cache/f'seed{seed}.json').read_text())['sha256']
    # Private verified pre-change cache. Check all other defaults strictly.
    former = dict(PARAMS, threads=2)
    former.pop('backarc_strip', None)
    sim = plate_checkpoint._read(file, 217, seed, 2, 1, prior_params=(former, dict(former, backarc_strip='any')))
    sim.p.setdefault('backarc_strip', 'any')
    assert sim.t == -40.
    rows = []
    with patch.object(PlateSim, '_backarc_extension', lambda s, *a: observe(s, rows, *a)):
        for n in range(11):
            if n:
                sim.step()
            if n % 5 == 0:
                with np.load(src/f't{sim.t:+07.1f}.npz') as data:
                    check(data, sim.state(), seed)
    print('verified', seed)
    return summary(rows)


def history(root):
    rows = []
    with patch.object(PlateSim, '_backarc_extension', lambda s, *a: observe(s, rows, *a)):
        earth_forced.verify(root, 'complete', 130, 85)
    summary(rows)
    print([r for r in rows if any(h < 1. for h in r[4])])
    assert min(h for r in rows if r[0] == -86 for h in r[4]) < .002


if __name__ == '__main__':
    if sys.argv[1] == 'earth':
        history(Path(sys.argv[2]))
    else:
        assert sum(mature(Path(sys.argv[1]), s) for s in range(1001, 1007)) > 0
