"""Resolve the change in ocean capacity and dynamic support along common paths."""
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.isostasy import ocean_depth
from track import OUT, PAIRS
from budget import low


def inventory(f, a, t):
    c = f['cont']
    sea = float(f['sea'])
    w = a[~c]
    z = f['z'][~c]
    depth = ocean_depth(t-f['born'][~c])
    return dict(sea=sea, ocean=w.sum(), depth=np.average(depth, weights=w),
                mantle=w@f['mantle'][~c], uplift=w@(z+sea+depth-f['mantle'][~c]),
                dry=w@np.maximum(z,0), continental=a[c]@np.maximum(-f['z'][c],0))


def capacity(x, y):
    def mean(k):
        return .5*(y[k]+x[k])
    def diff(k):
        return y[k]-x[k]
    a = mean('ocean')
    parts = dict(area=-(mean('sea')+mean('depth'))*diff('ocean')/a, age=-diff('depth'),
                 mantle=diff('mantle')/a, other=diff('uplift')/a, dry=-diff('dry')/a,
                 continental=-diff('continental')/a)
    np.testing.assert_allclose(sum(parts.values()), diff('sea'), atol=.01)
    return dict(**parts, total=diff('sea'))


def split(a, first, last, j, good, reading):
    x, y = first['mantle'], last['mantle']
    z = first[reading]
    h = last[reading][j]
    groups = dict(flood=good & low(z) & (h <= 0), rise=good & low(z) & (h > 0) & ~low(h),
                  both=good & (z > 0) & (h > 0))
    rows = {}
    for key, group in groups.items():
        def mean(v):
            return np.average(v[group], weights=a[group])
        total = mean(y[j]-x)
        travel_a, travel_b = mean(x[j]-x), mean(y[j]-y)
        rows[key] = dict(total=total, travel_a=travel_a, time_a=total-travel_a,
                         travel_b=travel_b, time_b=total-travel_b)
    return rows


def analyze(a):
    results = {}
    for name, mode in PAIRS:
        path = OUT/f'{name}-{mode}'
        with np.load(path/'0.npz') as f:
            first = dict(f)
        good = first['cont'].copy()
        row = results[path.name] = {}
        for i in range(1,11):
            with np.load(path/f'{i}.npz') as f:
                good &= f['good']
                if i not in (5,10):
                    continue
                last = dict(f)
            j = last['j']
            r = row[i] = {k:split(a, first, last, j, good, k) for k in ('z','marine')}
            r['capacity'] = capacity(inventory(first,a,-250), inventory(last,a,i-250))
            print(path.name, i, 'sea', *np.round(list(r['capacity'].values()),1))
            if i == 10:
                for mode in ('z','marine'):
                    for tag, d in r[mode].items():
                        print(mode, tag, *np.round(list(d.values()),1))
    return results


if __name__ == '__main__':
    results = analyze(CubeSphere(217).area)
    (OUT/'mechanisms.json').write_text(json.dumps(results, indent=2, allow_nan=False))
