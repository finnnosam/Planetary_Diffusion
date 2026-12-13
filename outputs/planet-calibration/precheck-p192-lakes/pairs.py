"""Pass 192. Check the initial states and report area-weighted land height percentiles."""
import json
import sys
from pathlib import Path

import numpy as np
from planet_earth.reference import ice_mask
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import OUTPUTS, marine_surface


def heights(g, z, valid):
    result = []
    for surface in (z, marine_surface(z, g)[0]):
        ii = np.flatnonzero(valid & (surface > 0))
        ii = ii[np.argsort(surface[ii])]
        area = g.area[ii].cumsum()
        result.extend(surface[ii[np.searchsorted(area, area[-1]*np.array([.50, .99]))]])
    return result


def main(sw):
    g = CubeSphere(217)
    earth = np.load(OUTPUTS/'planet-reference/earth-n217.npz')['elevation_m'].astype(float)
    print('Raw p50, p99, marine p50, p99 (m)')
    print('Earth', heights(g, earth, ~ice_mask(g)))
    rules = ['linear', 'exact']
    rows = {k: [] for k in rules}
    for seed in [0, *range(1001, 1007)]:
        paths = [sw/f'lake_fill_rule-{k}/seed{seed}' if seed else
                 sw.parent/f'earth-p192-{k}/historical/seed0' for k in rules]
        with np.load(paths[0]/'snapshots/t-0250.0.npz') as a, np.load(paths[1]/'snapshots/t-0250.0.npz') as b:
            assert sorted(a.files) == sorted(b.files)
            assert all(np.array_equal(a[k], b[k], equal_nan=True) for k in a)
        if not seed:
            continue
        x, y = [json.loads((f/'stats.json').read_text())['params_effective'] for f in paths]
        assert x['water_volume_km3'] == 1335000000 and x['threads'] == 2
        assert x.keys() == y.keys() and [k for k in x if x[k] != y[k]] == ['lake_fill_rule']
        assert [x['lake_fill_rule'], y['lake_fill_rule']] == rules
        for rule, folder in zip(rules, paths):
            window = []
            for t in range(-40, 1, 5):
                z = np.load(folder/f'snapshots/t{t:+07.1f}.npz')['elevation_m'].astype(float)
                window.append(heights(g, z, True))
            rows[rule].append(window)
    for k in rules:
        print(k, 'window', np.mean(rows[k], axis=(0, 1)).round(2),
              'endpoint', np.mean(np.array(rows[k])[:, -1], axis=0).round(2))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
