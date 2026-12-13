"""Check post-192 Earth Start, the replay prefix, and the post-193 checkpoints."""
import json
from pathlib import Path
import sys

import numpy as np

from planet_grid.paths import OUTPUTS
from scripts.earth_drift import AGES, snapshot


def check(root):
    old = OUTPUTS/'planet-calibration/earth-p192-exact/historical'
    new = root/'historical'
    a, b = [json.loads((p/'seed0/history.json').read_text()) for p in [old, new]]
    assert a['changes'] == {'lake_fill_rule': 'exact'} and b['changes'] == {}
    for k in ['series', 'events', 'initial_ids', 'margin_budget', 'relief']:
        assert a[k] == b[k], k
    assert len(a['series']) == 251
    for t in AGES:
        with np.load(snapshot(old, 0, t)) as u, np.load(snapshot(new, 0, t)) as v:
            assert set(u.files) == set(v.files)
            for k in u:
                np.testing.assert_array_equal(u[k], v[k])
    print('Original free motion identical to pass 192', len(AGES), 'maps', len(u.files), 'fields', b['margin_budget'])
    printed = [json.loads(line) for line in (root/'forced/history.jsonl').read_text().splitlines()]
    rerun = [json.loads(line) for line in (root/'funded/history.jsonl').read_text().splitlines()]
    for x, y in zip(printed, rerun):
        assert x == y, x['t']
    print('Matched rows in repeat', min(len(printed), len(rerun)))
    for folder in ('forced', 'funded', 'complete'):
        p = root/folder
        s = [json.loads(line) for line in (p/'history.jsonl').read_text().splitlines()]
        print(folder, len(s), 'minimum', min(r['minimum'] for r in s), 'peak', max(r['peak'] for r in s))
        assert all(np.isfinite(r[k]) for r in s for k in ['land', 'sea', 'volume_km3'])
        assert all(r['minimum'] > 0 for r in s)


def compare_stats(sweep):
    for seed in range(1001, 1007):
        name = Path('lake_fill_rule-exact')/f'seed{seed}'/'stats.json'
        original = OUTPUTS/'planet-calibration/sweep-20261212-212628'
        a, b = [json.loads((src/name).read_text()) for src in (original, sweep)]
        assert len(b['series']) == 251
        assert {k for k in a.keys() | b.keys() if a.get(k) != b.get(k)} <= {'seconds'}
        assert not b.get('margin_budget', {}).get('flow_overdraw_nodes')
        print('statistics identical except run time', seed, b.get('margin_budget', {}))


if __name__ == '__main__':
    check(Path(sys.argv[1]))
    if len(sys.argv) > 2:
        compare_stats(Path(sys.argv[2]))
