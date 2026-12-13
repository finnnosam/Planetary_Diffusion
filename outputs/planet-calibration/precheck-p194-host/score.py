"""Concise paired report after Earth Motion --report on each arm."""
import json
from pathlib import Path
import sys

import numpy as np


def summary(root, folder):
    path = root/('comparison' if folder == 'forced' else 'comparison-'+folder)
    data = json.loads((path/'metrics.json').read_text())
    print(folder)
    for name, k in data['integrity'].items():
        print(name, k['peak_m'], k['min_m'], k['zero_ma'], k.get('before_erosion'))
    print('submerged early, late, modern')
    sub = data['submerged_pct_continent']
    print(sub['250'], np.mean([v for t, v in sub.items() if int(t) <= 40], 0), sub['0'])
    print('coverage', data['coverage'])
    for n in ('1', '3'):
        for key in ('raw', 'marine'):
            s = data['scores'][n][key]
            print(n, key, s['improved'], 'wins', len(s['lower']), 'median error reduction',
                  round(100*(1-s['prescribed']['median_m']/s['free']['median_m']), 2))
            for arm in ('free', 'prescribed'):
                print(arm, np.round(list(s[arm].values()), 3))
    return data


if __name__ == '__main__':
    root = Path(sys.argv[1])
    old = summary(root, sys.argv[3] if len(sys.argv) > 3 else 'forced')
    if len(sys.argv) > 2:
        folder = sys.argv[2]
        new = summary(root, folder)
        assert old['integrity']['free'] == new['integrity']['free']
        for t, rows in old['terrain']['1'].items():
            assert rows[:2] == new['terrain']['1'][t][:2]
        data = json.loads((root/folder/'allocations.json').read_text())
        assert [row['age'] for row in data] == list(range(240, 0, -1))
        print('sums', {k: sum(r[k] for r in data) for k in ['attempts', 'moved', 'extra', 'area', 'continental']})
        print('extra in N stages', sum(r['extra'] > 0 for r in data))
        print('largest errors', {k: max(r[k] for r in data) for k in
                                 ['relative_error', 'crust_error', 'sediment_error']})
