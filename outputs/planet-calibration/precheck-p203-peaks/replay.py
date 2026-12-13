"""Build a usable mature cache and independently verify a complete development trajectory."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_reviews.crust_budget import trench_arrivals
from planet_tectonics.plates import PlateSim
from scripts import preview_branch as branch
from scripts.simulate_plates import summary
from tools.max_elevation import run_max

build = branch.simulate


def defaults(source):
    # The only departures from the common simulation allowed in this replay.
    p = branch.run_params(source/'seed1001')
    return {k: p[k] for k in ('lake_fill_rule', 'backarc_strip')}


def measured(seed, cache, source, years, changes):
    assert years == 40 and changes is None
    folder = source/f'seed{seed}'
    info = json.loads((folder/'stats.json').read_text())
    rows = []
    first, last = PlateSim.step, PlateSim._backarc_strips
    extension = PlateSim._backarc_extension
    counts = dict(new=0, below=0, overdraw=0, donors=0, unread_carried=0)

    def sample(sim):
        state = sim.state()
        age = int(-sim.t)
        maximum = float(np.max(state['elevation_m']))
        minimum = float(np.min(state['crust_thickness_m']))
        assert np.isfinite(maximum) and np.isfinite(minimum) and minimum > 0.
        recorded = summary(sim, state)
        assert recorded['max_elevation_m'] == maximum
        recorded['trench_arrivals'] = trench_arrivals(state, sim.g, sim.p)
        recorded = json.loads(json.dumps(recorded, default=float, allow_nan=False))
        reference = info['series'][250-age]
        assert set(recorded) == set(reference) | {'max_elevation_m'}
        for key in reference:
            assert recorded[key] == reference[key], (seed, age, key)
        if age == 0:
            counts['unread_carried'] = sum(e.get('unread_carried', 0) for e in sim.events)
        rows.append(dict(time_myr=sim.t, max_elevation_m=maximum, min_crust_m=minimum))
        if age > 40 and age % 10 == 0:
            with np.load(folder/f'snapshots/t{sim.t:+07.1f}.npz') as archive:
                branch.check(archive, state, seed)
        if age % 50 == 0:
            print('verified', seed, age, 'Ma, peak so far', max(r['max_elevation_m'] for r in rows), flush=True)

    def step(sim):
        if sim.t == -250:
            sample(sim)
        first(sim)
        sample(sim)

    def take(sim, near, distance, thick, remaining):
        out = extension(sim, near, distance, thick, remaining)
        used = out < 0.
        counts['donors'] += int(used.sum())
        counts['overdraw'] += int(np.count_nonzero((remaining[used]+out[used]) < sim.p['breakup_thick_m']-1.e-6))
        return out

    def credit(sim):
        sites = set()
        # The update can run before the first step with any active extension.
        for i, f, _ in getattr(sim, 'backarc_steps', ()):
            slot = sim.owner_slot[i]
            pl = sim.plates[slot]
            k = sim._claim_idx[slot, f]
            if not (pl.mask[k] and pl.cont[k]):
                sites.add((slot, k))
        last(sim)
        for slot, k in sites:
            counts['new'] += 1
            h = sim.plates[slot].thick[k]
            counts['below'] += int(h < sim.p['breakup_thick_m']-np.spacing(h))

    with ExitStack() as stack:
        stack.enter_context(patch.dict(branch.PARAMS, defaults(source)))
        for key, fn in [('step', step), ('_backarc_extension', take), ('_backarc_strips', credit)]:
            stack.enter_context(patch.object(PlateSim, key, fn))
        result = build(seed, cache, source, years, changes)
    assert len(rows) == 251 and result['verified_saves'] == 9
    assert counts['unread_carried'] == 0
    assert result['margin_budget'] == info.get('margin_budget', {})
    policy = defaults(source)['backarc_strip']
    if policy in ('breakup', 'reserve'):
        assert counts['below'] == 0
    if policy == 'reserve':
        assert counts['overdraw'] == 0
    record = dict(years=info['years'], params_effective=info['params_effective'], series=rows, present=rows[-1],
                  counts=counts)
    (cache/f'heights-{seed}.json').write_text(json.dumps(record, allow_nan=False))
    return result


def read(cache):
    from tools.max_elevation import _series

    src = Path(json.loads((cache/'verified.json').read_text())['source'])
    for seed in range(1001, 1007):
        assert branch.digest(cache/f'seed{seed}.npz') == json.loads((cache/f'seed{seed}.json').read_text())['sha256']
        info = json.loads((cache/f'heights-{seed}.json').read_text())
        heights = _series(info)
        folder = src/f'seed{seed}'
        maps = list((folder/'snapshots').glob('t*.npz'))
        assert len(maps) == 30
        for file in maps:
            with np.load(file) as d:
                assert heights[float(d['time_myr'])] == float(d['elevation_m'].max())
        peak = max((v, t) for t, v in heights.items())
        low = min((r['min_crust_m'], r['time_myr']) for r in info['series'])
        print(seed, 'stored', run_max(folder), 'all', peak, 'thinnest', low,
              'over limit', sum(v > 8850. for v in heights.values()), info['counts'])


if __name__ == '__main__':
    if sys.argv[1] == '--read':
        read(Path(sys.argv[2]))
    else:
        source = Path(sys.argv[1])
        with patch.dict(branch.PARAMS, defaults(source)), patch.object(branch, 'simulate', measured):
            branch.main(['--build', str(source), '--workers', sys.argv[2]])
