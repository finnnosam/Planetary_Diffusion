"""Compare signed changes of matched lowland surfaces, always younger minus older."""
import json
from pathlib import Path
import sys

import numpy as np
from planet_grid.paths import OUTPUTS
from planet_reviews.geography import wmedian
from scripts.earth_event_atlas import save

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'precheck-p225-earth'))
from compare225 import AGES, SIM, SRC, NAMES, curves, delta

OUT = OUTPUTS / 'earth-vertical-226'


def sea_change(curve, old, young):
    # Both series use modern sea as their datum. No values inside the Miller gap.
    if young == 0:
        t, z = curve
        if t.min() <= old <= t.max():
            return -np.interp(old, t, z)
        return None
    return delta(curve, old, young)


def summarize(changes, weights, sea):
    """Changes are per-site changes, not differences between regional medians."""
    vals = {}
    for name, x in changes.items():
        vals[name] = np.average(x, weights=weights)
        vals[name + '_median'] = wmedian(x, weights)
    for name, change in sea.items():
        vals[name + '_sea'] = change
        vals[name + '_ground'] = vals['earth_relative'] + change
        vals[name + '_ground_median'] = vals['earth_relative_median'] + change
    vals['sea_for_native_match'] = vals['native_ground'] - vals['earth_relative']
    vals['sea_for_map_match'] = vals['map_ground'] - vals['earth_relative']
    return vals


def run():
    OUT.mkdir(exist_ok=True)
    a = dict(np.load(SIM / 'points.npz'))
    ids = a['site'] - 1
    assert np.unique(ids).size == len(ids) and (a['key'][:46] >= 0).all()
    with np.load(SRC / 'paired.npz') as p:
        np.testing.assert_array_equal(a['cells'], p['cells'][ids])
        earth = p['z'][0, 0, AGES // 5][:, ids]
    levels, native, raw, smooth = [], [], [], []
    for t in AGES:
        with np.load(SIM / f'sample/{t:03}.npz') as d:
            np.testing.assert_allclose(d['z'] + d['sea'], d['ground'], atol=1e-3)
            np.testing.assert_allclose(d['sea'], d['sea'][0])
            levels.append(d['sea'][0])
            native.append(d['ground'])
            raw.append(d['raw'])
            smooth.append(d['smooth'])
    levels = np.array(levels)
    fields = dict(earth_relative=earth, native_ground=np.array(native), smooth_ground=np.array(smooth),
                  map_relative=np.array(raw), map_ground=np.array(raw) + levels[:, None])
    assert np.isfinite(list(fields.values())).all()
    reg, w = a['region'], a['area']
    lon, lat = a['cells'] % 360 - 179.5, 89.5 - a['cells'] // 360
    masks = {name: reg == i for i, name in enumerate(NAMES)}
    masks.update(North=(reg == 0) & (lat > -25), South=(reg == 0) & (lat < -25),
                 West=(reg == 1) & (lon < -65), East=(reg == 1) & (lon > -65),
                 Chaco=(reg == 2) & (lat > -32) & (lat < -26) & (lon < -60) & (lon > -63),
                 Mesopotamia=(reg == 2) & (lat > -31) & (lat < -28) & (lon > -59) & (lon < -57))
    histories = curves()
    pairs, contrasts = [], []
    for i, old in enumerate(AGES):
        for j, young in enumerate(AGES[:i]):
            diff = {key: v[j] - v[i] for key, v in fields.items()}
            sea = {name: sea_change(v, old, young) for name, v in histories.items()}
            by_region = {}
            for region, k in masks.items():
                stats = summarize({name: v[k] for name, v in diff.items()}, w[k], sea)
                row = dict(region=region, older=int(old), younger=int(young), sites=int(k.sum()),
                           model_sea=levels[j]-levels[i], **stats)
                pairs.append(row)
                by_region[region] = row
            for left, right in [('North', 'South'), ('West', 'East'), ('Chaco', 'Mesopotamia'),
                                ('Amazon', 'Parana')]:
                contrasts.append(dict(first=left, second=right, older=old, younger=young, **{
                    key: by_region[left][key]-by_region[right][key]
                    for key in fields}))
    save(OUT / 'movement.csv', pairs)
    save(OUT / 'contrasts.csv', contrasts)
    data = json.dumps([r for r in pairs if r['region'] in NAMES[:3]], allow_nan=False)
    html = Path(__file__).with_name('viewer.html')
    if html.exists():
        (OUT / 'index.html').write_text(html.read_text(encoding='utf8').replace('__ROWS__', data), encoding='utf8')


if __name__ == '__main__':
    run()
