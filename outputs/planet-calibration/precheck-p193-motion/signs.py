"""How often do the persistent historical signs occur in the generated worlds?"""
import json
from pathlib import Path
import sys

import numpy as np

from basins import SW, G, LATE, OUTPUTS, snapshot, ice_mask
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p192-lakes'))
from pairs import heights


def signs():
    geo = json.loads((SW/'reviews/geography.json').read_text())
    rows = json.loads(Path(__file__).with_name('generated.json').read_text())
    earth = np.load(OUTPUTS/'planet-reference/earth-n217.npz')['elevation_m'].astype(float)
    h = heights(G, earth, ~ice_mask(G))
    arm = 'lake_fill_rule-exact'
    p50 = []
    for seed in range(1001, 1007):
        values = []
        for t in LATE:
            with np.load(snapshot(SW/arm, seed, t)) as data:
                values.append(heights(G, data['elevation_m'].astype(float), True)[::2])
        p50.append(np.mean(values, 0))
    for i, ext in enumerate(['', '_marine']):
        def show(k, target, vals):
            print(ext or 'raw', k, 'earth', round(target, 3), 'mean', round(np.mean(vals), 3),
                  'worlds below/above', sum(v < target for v in vals), sum(v > target for v in vals))
        for k in ['land', 'small_islands', 'far300', 'low_far300', 'largest_low']:
            show(k, geo['earth'+ext][k], [s['window'+ext][k] for s in geo[arm].values()])
        show('median', h[2*i], np.array(p50)[:, i])
        rr = [r for r in rows if r['metric'] == ('marine' if ext else 'raw')]
        show('lowland area', next(r['total'] for r in rr if r['arm'] == 'earth'),
             [np.mean([r['total'] for r in rr if r['seed'] == seed and r['arm'] == 'exact'])
              for seed in range(1001, 1007)])


if __name__ == '__main__':
    signs()
