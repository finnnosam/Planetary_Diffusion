"""Read regional Moho estimates only after predictions.npz has been frozen."""
import csv
import hashlib
import json

import numpy as np

from planet_earth.crust1 import crust1_cell
from planet_grid.sphere_graph import CubeSphere
from predict import OUT, REF

PRIMARY = ('usgs_na', 'usgs_au', 'sam_pts')
ARMS = ('prior', 'rank', 'random', 'zero', 'ocean', 'rotated', 'thermal', 'sediment', 'both')


def matches(g, pred, obs, arms=ARMS):
    cells = crust1_cell(g)
    for name in (*PRIMARY, 'grad_eu', 'alps_rf', 'china_pts', 'ausmoho_pts', 'sam_grid'):
        station = name.endswith(('_pts', '_rf'))
        h = obs[name].astype(float)
        take = pred['land'] & np.isfinite(h)
        if not take.any() or not 10 < np.median(h[take]) < 80:
            raise ValueError(f'Check {name} depth units and coverage')
        # The cached station means count each station equally within a node.
        # Grids use the same node-area weights on prediction and measurement.
        w = obs[name+'_n'][take] if station else g.area[take]
        ids, index = np.unique(cells[take], return_inverse=True)
        total = np.bincount(index, weights=w)

        def mean(x):
            return np.bincount(index, weights=x[take]*w)/total

        lat = 89.5-ids//360
        group = dict(cell=ids, block=(ids//360//10)*36+ids%360//10,
                     weight=np.cos(np.radians(lat)) if station else total, z=mean(pred['z']),
                     **{arm: mean(pred[arm]) for arm in arms})
        yield name, dict(group, h=mean(h))
        if name == 'sam_pts':
            yield name+'_local', dict(group, h=mean(h+(pred['z']-obs['sam_pts_elev'])/1000))
        elif name not in PRIMARY:
            yield name+'_sea', dict(group, h=mean(h+pred['z']/1000))


def metrics(group, arm, mask):
    w = group['weight'][mask]
    w = w/w.sum()
    x, y = group[arm][mask], group['h'][mask]
    dx, dy = x-w@x, y-w@y
    e = x-y
    return dict(cells=len(w), observed=w@y, predicted=w@x, bias=w@e, mae=w@abs(e),
                rms=np.sqrt(w@e**2), centered_rms=np.sqrt(w@(dx-dy)**2),
                sd_prediction=np.sqrt(w@dx**2), sd_observed=np.sqrt(w@dy**2),
                r=(w@(dx*dy))/np.sqrt((w@dx**2)*(w@dy**2)))


def paired(groups, arm, baseline, draws=10000):
    """Resample occupied ten-degree tiles within each source, pairing predictions by tile."""
    rng = np.random.default_rng(184)
    diff = []
    samples = []
    for name in PRIMARY:
        group = groups[name]
        ix = np.unique(group['block'], return_inverse=True)[1]
        w = group['weight']
        delta = np.abs(group[arm]-group['h'])-np.abs(group[baseline]-group['h'])
        totals = np.bincount(ix, weights=w)
        sums = np.bincount(ix, weights=w*delta)
        pick = rng.integers(0, len(sums), size=(draws, len(sums)))
        samples.append(sums[pick].sum(axis=1)/totals[pick].sum(axis=1))
        diff.append(float(sums.sum()/totals.sum()))
    return dict(regions=diff, mean=float(np.mean(diff)),
                interval=np.percentile(np.mean(samples, axis=0), [2.5, 97.5]).tolist())


def main():
    path = OUT/'predictions.npz'
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    g = CubeSphere(217)
    columns = OUT/'columns.npz'
    with np.load(path) as pred, np.load(columns) as extra, np.load(REF/'moho-independent-n217.npz') as obs:
        groups = dict(matches(g, {**pred, **extra}, obs))
    rows = []
    for name, group in groups.items():
        z = group['z']
        for band, mask in [('land', z > 0), ('low', z <= 500), ('high', z > 2000)]:
            if mask.sum() < 3:
                continue
            for arm in ARMS:
                rows.append(dict(source=name, band=band, arm=arm, **metrics(group, arm, mask)))
    with (OUT/'scores.csv').open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(prediction_sha256=digest,
                   columns_sha256=hashlib.sha256(columns.read_bytes()).hexdigest(),
                   blocks={k: len(np.unique(groups[k]['block'])) for k in PRIMARY},
                   mae={a: np.mean([r['mae'] for r in rows if r['source'] in PRIMARY
                                    and r['band'] == 'land' and r['arm'] == a]) for a in ARMS},
                   comparisons={a+'_minus_'+b: paired(groups, a, b)
                                for a, b in [('ocean', 'zero'), ('ocean', 'random'), ('ocean', 'rotated'),
                                             ('zero', 'random'), ('random', 'rank'), ('thermal', 'zero'),
                                             ('sediment', 'zero'), ('both', 'sediment'), ('both', 'thermal')]})
    print(summary)
    (OUT/'scores.json').write_text(json.dumps(summary, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    main()
