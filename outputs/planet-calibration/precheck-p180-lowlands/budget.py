"""Separate changes in the land population from changes on the same travelling samples."""
from math import comb
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import wmedian
from planet_reviews.atlas_terrain import readings
from scripts.earth_history import read_earth
from track import BASE, OUT, PAIRS, TERMS


def attribution(start, deltas, weights):
    # All subset medians on fixed paired dry samples. A global translation
    # commutes with every median and contributes its exact solved difference.
    keys = [k for k in deltas if k != 'water']
    n = len(keys)
    med = []
    for mask in range(1 << n):
        h = start.copy()
        for bit, key in enumerate(keys):
            if mask & (1 << bit):
                h += deltas[key]
        med.append(wmedian(h, weights))
    parts = {'water': float(deltas['water'][0])}
    for bit, k in enumerate(keys):
        flag = 1 << bit
        parts[k] = sum((med[m | flag]-med[m])/(n*comb(n-1, m.bit_count()))
                       for m in range(1 << n) if not m & flag)
    return parts


def low(z):
    # Classify the same published values as the replay. Some fitted
    # columns round to exactly 200 m on conversion to the state dtype.
    return (z > 0) & (z.astype(np.float32) <= 200)


def summarize(area, group, z, h, changes):
    paired = group & (z > 0) & (h > 0)
    start = low(z) & group
    end = low(h) & group
    masks = dict(flood=start & (h <= 0), rise=start & (h > 0) & ~end, remain=start & end,
                 exposed=(z <= 0) & end, lowered=(z > 0) & ~start & end)
    def size(m):
        return area[m].sum()/1e12
    groups = {}
    for k, m in masks.items():
        row = dict(area=size(m))
        if m.any():
            row.update({key: np.average(d[m], weights=area[m]) for key, d in changes.items()})
            row['height'] = np.average((h-z)[m], weights=area[m])
            np.testing.assert_allclose(sum(row[key] for key in changes), row['height'], atol=.01)
        groups[k] = row
    a = area[paired]
    start_m, end_m = (wmedian(x[paired], a) for x in (z, h))
    terms = attribution(z[paired], {k: d[paired] for k,d in changes.items()}, a)
    np.testing.assert_allclose(sum(terms.values()), end_m-start_m, atol=.01)
    return dict(total=size(group), paired=size(paired), low_start=size(start), low_end=size(end),
                median_start=start_m, median_end=end_m, change=end_m-start_m, terms=terms, groups=groups)


def analyze(pair, area):
    name, mode = pair
    path = OUT/f'{name}-{mode}'
    with np.load(path/'0.npz') as f:
        first = dict(f)
    matched = first['cont'].copy()
    interior = first['inside'].copy()
    result = {}
    for i in range(11):
        with np.load(path/f'{i}.npz') as f:
            j = f['j']
            matched &= f['good']
            interior &= f['inside'][j] & matched
            if i not in (5,10):
                continue
            last = dict(f)
        row = {}
        for reading in ('z', 'marine'):
            z = first[reading]
            h = last[reading][j]
            initial = first['cont'] & low(z)
            changes = {k:last[k][j]-first[k] for k in TERMS}
            if reading == 'marine':
                changes['fill'] = h-last['z'][j]-(z-first['z'])
            a = row[reading] = dict(initial_low=area[initial].sum()/1e12,
                                   unmatched=area[initial & ~matched].sum()/1e12,
                                   initial_cont=area[first['cont']].sum()/1e12)
            for when, x in (('start',z), ('end',last[reading])):
                a[when] = dict(median=wmedian(x[x>0], area[x>0]), low=area[low(x)].sum()/1e12,
                               land=area[x>0].sum()/1e12)
            for key, mask in [('all',matched), ('interior',interior)]:
                a[key] = summarize(area, mask, z, h, changes)
        result[i] = row
    return result


def atlas():
    result = {}
    for age in (250,245,240):
        data = {'Earth':read_earth(age)}
        for name, mode in PAIRS:
            data[name+'-'+mode] = np.load(BASE/name/f'{mode}.npy')[250-age]
        result[age] = {k:readings(z) for k,z in data.items()}
    return result


if __name__ == '__main__':
    g = CubeSphere(217)
    results = dict(atlas=atlas())
    for pair in PAIRS:
        results['-'.join(pair)] = analyze(pair, g.area)
        print(*pair, flush=True)
    (OUT/'budget.json').write_text(json.dumps(results, indent=2, allow_nan=False))
