"""Tabulate the preset extension tests for the prescribed transfer windows."""
import json
from pathlib import Path
import sys

import numpy as np
from planet_grid.sphere_graph import CubeSphere


def flat(series, field):
    return [item for window in series for item in window[field]]


def compare(name):
    data = json.loads(Path(__file__).with_name(name+'.json').read_text())
    base, arm = [flat(data[k], 'steps') for k in ('original', 'both')]
    cases = dict(short=[(130, 128), (85, 83), (51, 50)], recurrence=[(t, t-10) for t in (130, 85, 51)],
                 other=[(t, t-10) for t in (240, 180, 40, 20)])
    for key in data:
        assert len(data[key]) == len(cases[name])
        for window, (age, stop) in zip(data[key], cases[name], strict=True):
            assert [r['arrival'] for r in window['steps']] == list(range(age-1, stop-1, -1))

    def metric(key, kind):
        fn = sum if kind in ('excess', 'eroded') else max
        return np.array([fn(r[kind] for r in w['steps']) for w in data[key]])

    def pair(kind):
        a, b = [metric(k, kind) for k in ('original', 'both')]
        print(kind, a.round(2), b.round(2))
        return a, b

    flags = {}
    p0, p = pair('high')
    c0, c = pair('cut')
    m0, m = pair('material')
    x0, x = pair('excess')
    v0, v = pair('eroded')
    pair('peak')
    flags['material'] = m.max() <= m0.max()
    flags['erosion'] = v.sum() < v0.sum()
    if name == 'other':
        flags['high'] = p.max() <= p0.max()
        flags['excess'] = x.sum() < x0.sum()
    else:
        flags['cut'] = c.max() <= c0.max()
        flags['excess'] = np.all(x < x0)
        flags['high'] = (np.count_nonzero(p-8850. <= .5*(p0-8850.)) >= 2 and np.all(p <= 1.01*p0))
        if name == 'short':
            flags['vs rounding'] = np.count_nonzero(p-8850. <= .5*(metric('once', 'high')-8850.)) >= 2
    flags['peak'] = all(b['peak'] <= max(a['peak'], 8850.) for a, b in zip(base, arm, strict=True))
    delta = np.mean([b['mismatch']-a['mismatch'] for a, b in zip(base, arm, strict=True)])
    flags['mismatch'] = delta <= .5
    residual = max(max(r['crust'], r['sediment']) for r in arm)
    lower = min(r['minimum'] for r in arm)
    print('mismatch change, maximum stage residual, thinnest', delta, residual, lower)
    flags['residual'] = residual < 1.e-6
    flags['positive'] = lower > 0.
    spacing = np.sqrt(CubeSphere(217).area.mean())/1.e3
    for field in ('records', 'hidden'):
        items = flat(data['both'], field)
        distances = [r['travel_km'] for r in items]
        weight = [r['area_km2'] for r in items]
        travel = np.average(distances, weights=weight) if weight else 0.
        print(field, len(items), 'mean km', travel, 'grid', spacing)
        flags[field] = travel < spacing
    failed = [key for key in flags if not flags[key]]
    print(name, 'failed', failed)
    return not failed


if __name__ == '__main__':
    sys.exit(0 if all(compare(name) for name in sys.argv[1:]) else 1)
