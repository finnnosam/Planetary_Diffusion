"""Follow actual late development mergers and calculate both exposed alternatives on copies."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import copy
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics.plates import PARAMS
from scripts import plate_checkpoint
from scripts.preview_branch import check, digest
for name in ('precheck-p198-strips', 'precheck-p200-hidden'):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/name))
from measure import BASE
from layers import exposed, NAMES


def branch(cache, seed):
    assert json.loads((cache/'verified.json').read_text())['source'] == str(BASE.resolve())
    file = cache/f'seed{seed}.npz'
    assert digest(file) == json.loads((cache/f'seed{seed}.json').read_text())['sha256']
    prior = dict(PARAMS, threads=2)
    prior.pop('backarc_strip', None)
    sim = plate_checkpoint._read(file, 217, seed, 2, 1, prior_params=(prior, dict(prior, backarc_strip='any')))
    sim.p.setdefault('backarc_strip', 'any')
    assert sim.p['backarc_strip'] == 'any' and sim.t == -40.
    return sim


def peak(pl):
    return float(pl.thick[pl.mask & pl.cont].max(initial=0.))


def proposals(sim, small, k, j, big, sh):
    result = {}
    for mode in ('capacity', 'dual'):
        dummy = copy.copy(big)
        for field in NAMES:
            setattr(dummy, field, getattr(big, field).copy())
        shares = {name: arr.copy() for name, arr in sh.items()}
        try:
            record = exposed(sim, small, k, j, dummy, shares, mode)
        except ValueError as e:
            if str(e) != 'No continental receiver for exposed column':
                raise
            return {'missing': True}
        if record is None:
            return {'ocean': True}
        result[mode] = record
    return result


def replay(cache, seed):
    sim = branch(cache, seed)
    src = BASE/f'seed{seed}/snapshots'
    rows = []
    merge, original, carry = sim.merge, sim._merge_shares, sim._carry_hidden

    def shares(small, k, j, free, big):
        sh, take = original(small, k, j, free, big)
        rows[-1].update(proposals(sim, small, k, j, big, sh))
        return sh, take

    def weld(big, small):
        row = dict(age=int(-sim.t), big=big.id, small=small.id, host=peak(big), donor=peak(small))
        rows.append(row)

        def stacked(other):
            assert other is small
            row['weld'] = peak(big)
            carry(other)
            row['buried'] = peak(big)

        with patch.object(sim, '_carry_hidden', stacked):
            merge(big, small)
        assert row['buried'] == peak(big)

    with ExitStack() as stack:
        stack.enter_context(patch.object(sim, 'merge', weld))
        stack.enter_context(patch.object(sim, '_merge_shares', shares))
        for step in range(41):
            if step:
                sim.step()
            if step % 5 == 0:
                with np.load(src/f't{sim.t:+07.1f}.npz') as data:
                    check(data, sim.state(), seed)
                print('checked', seed, sim.t, len(rows), 'mergers', flush=True)
    control = [r for r in json.loads((cache/f'audit-{seed}.json').read_text())['merges'] if r['t'] > -40]
    assert [(r['t'], r['plates']) for r in control] == [(-r['age'], [r['big'], r['small']]) for r in rows]
    return rows


def read(data):
    all_rows = []
    for seed, rows in data.items():
        active = [r for r in rows if 'dual' in r]
        all_rows.extend(rows)
        print(seed, 'mergers, with exposed, enlarged, doubled', len(rows), len(active),
              *(sum(r['dual']['max_ratio'] > t for r in active) for t in (1.5, 2.)),
              'missing', sum(r.get('missing', False) for r in rows))
    for key in ('host', 'donor', 'weld', 'buried'):
        if all_rows:
            row = max(all_rows, key=lambda r: r[key])
            print(key, 'max', row[key], 'age', row['age'], 'host', row['big'], 'donor', row['small'])
    for mode in ('capacity', 'dual'):
        items = [r[mode] for r in all_rows if mode in r]
        if not items:
            continue
        print(mode, len(items), 'nonempty mergers')
        for f in ('max_ratio', 'after_ratio', 'before', 'after'):
            print(f, max(i[f] for i in items))
        for f in ('donors', 'orphan', 'area_km2', 'over_km2', 'moved_km2', 'beyond_km2', 'under_km2'):
            print(f, sum(i[f] for i in items))
        print('mean distance', np.average([r['travel_km'] for r in items], weights=[r['area_km2'] for r in items]))


if __name__ == '__main__':
    out = Path(__file__).with_suffix('.json')
    if sys.argv[1] == '--read':
        read(json.loads(out.read_text()))
    else:
        with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
            tasks = {seed: pool.submit(replay, Path(sys.argv[1]), seed) for seed in range(1001, 1007)}
            data = {seed: job.result() for seed, job in tasks.items()}
        out.write_text(json.dumps(data, allow_nan=False, default=int))
        read(data)
