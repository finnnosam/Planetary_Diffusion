"""Upper bound on how often a new plate merger could immediately explain a height excursion."""
import json
from pathlib import Path
import sys

import numpy as np


def timing(cache):
    base = Path(json.loads((cache/'verified.json').read_text())['source'])
    populations = []
    for seed in range(1001, 1007):
        saved = base/f'seed{seed}'
        original = json.loads((saved/'stats.json').read_text())
        with np.load(saved/'snapshots/t-0250.0.npz') as snap:
            first = float(snap['elevation_m'].max())
        events = [r for r in original['event_list'] if r['kind'] == 'merge']
        audit = json.loads((cache/f'audit-{seed}.json').read_text())
        assert [(r['t'], [r['plate'], r['merged']]) for r in events] == [
            (r['t'], r['plates']) for r in audit['merges']]
        rows = audit['steps']
        assert [r['t'] for r in rows] == list(range(-249, 1))
        lag = np.array([min((r['t']-e['t'] for e in events if e['t'] < r['t']), default=np.inf) for r in rows])
        print(seed, 'merges', len(events), 'initial', round(first), 'maxima (age, lag after last merge)')
        print(*[(k, -rows[j]['t'], lag[j]) for k in ['before', 'cut', 'peak']
                for j in [np.argmax([r[k] for r in rows])]])
        columns = np.array([[True, r['before'] > 8850., r['cut'] > 10000.] for r in rows])
        values = np.array([columns[mask].sum(0) for mask in [lag == 1, lag <= 5, lag > 1, lag > 0]])
        assert np.array_equal(values[0]+values[2], values[3])
        print('steps, highs, deep cuts in next step, next five, non-immediate and all', values.tolist())
        populations.append(values)
    a = np.stack(populations)
    print('totals', a.sum(0).tolist(), 'worlds below half', int(np.sum(2*a[:, 0, 1] < a[:, 3, 1])))


if __name__ == '__main__':
    timing(Path(sys.argv[1]))
