"""Inspect each world's contrast. The unit of replication is the seed."""
import json
import numpy as np

from timing import DEST, DEVELOPMENT


def rows(seed, rule):
    data = json.loads((DEST/f'{seed}-{rule}.json').read_text())
    assert [x['t'] for x in data] == list(range(-40, 1))
    return data


def contrast(data, key):
    return np.array([np.mean([r[key] for r in data if center-5 < r['t'] <= center+5])
                     for center in (-30, -10)])


def report(seeds, rule):
    group = [rows(s, rule) for s in seeds]
    print(rule, seeds)
    for p in ('', 'moving_'):
        for metric in ('random', 'air', 'change', 'z_flip', 'marine_flip', 'other_random', 'other_air'):
            k = p+metric
            if k not in group[0][1]:
                continue
            pairs = np.stack([contrast(d, k) for d in group])
            print(k, np.round(pairs.mean(0), 4), 'ratios', np.round(pairs[:, 0]/pairs[:, 1], 2))
    print('peak', [round(max(r['peak'] for r in d)) for d in group])
    for k in group[0][-1]:
        if k.startswith(('z_', 'marine_')) and 'flip' not in k:
            series = [[r[k] for r in d if k in r and r['t'] > -40] for d in group]
            print(k, 'later and endpoint', round(np.mean(series), 4), round(np.mean(np.array(series)[:, -1]), 4))


if __name__ == '__main__':
    for seeds in (DEVELOPMENT, ('earth',)):
        for rule in ('control', 'arc'):
            if all((DEST/f'{s}-{rule}.json').exists() for s in seeds):
                report(seeds, rule)
