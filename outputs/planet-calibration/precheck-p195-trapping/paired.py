"""Verify common initial maps, settings, motion data, and both readings of the height distribution."""
import json
from pathlib import Path
import sys

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import OUTPUTS
from scripts.earth_drift import snapshot
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p192-lakes'))
from pairs import heights


def identical(files):
    with np.load(files[0]) as a, np.load(files[1]) as b:
        assert sorted(a.files) == sorted(b.files)
        for k in a:
            np.testing.assert_array_equal(a[k], b[k], err_msg=str(files[0])+' '+k)


def history(roots):
    for root, changes in zip(roots, [{}, {'lake_fill_rule': 'coupled'}], strict=True):
        init = json.loads((root/'initial.json').read_text())
        assert init['changes'] == changes
        path = root/'historical/seed0/history.json'
        if path.exists():
            info = json.loads(path.read_text())
            assert info['changes'] == changes
            print(root.name, len(info['series']), 'steps and start', info['margin_budget'])
    identical([snapshot(root/'historical', 0, 250) for root in roots])
    for t in range(240, 0, -1):
        identical([root/f'stages/{t:03d}.npz' for root in roots])
    print('Historical initial fields and all 240 stages match')


def distribution(sw):
    g = CubeSphere(217)
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as ref:
        earth = ref['elevation_m'].astype(float)
    print('Raw p50, p99, marine p50, p99 (m)')
    print('Earth', np.array(heights(g, earth, ~ice_mask(g))).round(2))
    rules = ['exact', 'coupled']
    rows = {k: [] for k in rules}
    for seed in range(1001, 1007):
        paths = [sw/f'lake_fill_rule-{k}' for k in rules]
        identical([snapshot(path, seed, 250) for path in paths])
        info = [json.loads((path/f'seed{seed}/stats.json').read_text()) for path in paths]
        print(seed, 'budgets', [m.get('margin_budget', {}) for m in info])
        x, y = [m['params_effective'] for m in info]
        assert x['water_volume_km3'] == 1335000000 and x['threads'] == 2
        assert x.keys() == y.keys() and [k for k in x if x[k] != y[k]] == ['lake_fill_rule']
        assert [x['lake_fill_rule'], y['lake_fill_rule']] == rules
        for rule, folder in zip(rules, paths):
            window = []
            for t in range(40, -1, -5):
                with np.load(snapshot(folder, seed, t)) as d:
                    window.append(heights(g, d['elevation_m'].astype(float), True))
            rows[rule].append(window)
    for k in rules:
        print(k, 'window', np.mean(rows[k], axis=(0, 1)).round(2),
              'endpoint', np.mean(np.array(rows[k])[:, -1], axis=0).round(2))


if __name__ == '__main__':
    history([OUTPUTS/'earth-motion-193', OUTPUTS/'earth-motion-195'])
    if len(sys.argv) > 1:
        distribution(Path(sys.argv[1]))
