"""Read the fixed modern masks and comparisons with the pass 185 no-reset control."""
import json

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from belts import OUT, ROOT
from exposure import exact
from measure import maps, heat_check
from predict import REF
from score import matches, metrics, paired, PRIMARY
from matched import compare


def read(g, arms):
    with np.load(ROOT/'thermal.npz') as t, np.load(ROOT/'placed.npz') as base:
        d = dict(z=t['z'], land=t['land'], stable=t['strain'] <= 1e-10,
                 strain=base['crust'], L_strain=t['placed'])
    for arm in arms[1:]:
        with np.load(OUT/f'{arm}.npz') as f:
            d[arm], d['L_'+arm] = f['crust'], f['thermal']
    return d


def thermal(g, d, arms, lab, mask):
    err = {}
    for k, ref in lab.items():
        err[k] = [float(np.average(abs(ref[mask]-d['L_'+a][mask]), weights=g.area[mask])) for a in arms]
    return err


def local_bootstrap(group, a, b):
    # Use a single draw per regional tile for the two predictions.
    ids = np.unique(group['block'], return_inverse=True)[1]
    w = group['weight']
    delta = np.abs(group[a]-group['h'])-np.abs(group[b]-group['h'])
    n = np.bincount(ids, weights=w)
    v = np.bincount(ids, weights=w*delta)
    pick = np.random.default_rng(186).integers(0, len(n), size=(10000, len(n)))
    samples = v[pick].sum(1)/n[pick].sum(1)
    return dict(tiles=len(n), change=float(v.sum()/n.sum()), interval=np.percentile(samples, [2.5, 97.5]).tolist())


def assess(g, tag):
    arms = (['strain', tag, 'elevation', 'footprint'] if tag == 'isotope'
            else ['strain', tag, tag+'-shift'])
    d, lab = read(g, arms), dict(maps(g))
    if tag == 'slab':
        with np.load(OUT/'arc.npz') as f:
            d['arc'], d['L_arc'] = f['crust'], f['thermal']
        arms[0] = 'arc'
    mask = d['land'].copy()
    if tag != 'arc':
        with np.load(OUT/('slab-events.npz' if tag == 'slab' else 'dated-events.npz')) as f:
            mask &= f['region']
    print('Order', arms)
    result = dict(arms=arms)
    labels = [('land', mask), ('high', mask & (d['z'] > 2000)),
              ('stable low', mask & (d['z'] <= 500) & d['stable'])]
    for k, sel in labels:
        result[k] = thermal(g, d, arms, lab, sel)
        print(k, 'MAE', {s: np.round(x, 2).tolist() for s, x in result[k].items()})
    result['heat'] = heat_check(g, mask, {'L_'+a: d['L_'+a] for a in arms})
    fields = ['z', 'h', *arms, *['L_'+a for a in arms]]
    with np.load(REF/'moho-independent-n217.npz') as obs:
        groups = dict(matches(g, dict(d, land=exact()), obs, fields[2:]))
        def collect(sel):
            items = matches(g, dict(d, land=sel), obs, arms)
            return dict([next(items)]) if tag != 'arc' else dict(items)
        full = collect(mask)
        low = collect(labels[-1][1])
    result['crust'] = {}
    regions = PRIMARY if tag == 'arc' else ('usgs_na',)
    for name in regions:
        p, h = full[name], groups[name]
        for label, group, sel in [
                ('land', p, p['z'] > 0), ('stable low', low[name], low[name]['z'] > 0),
                ('high', p, p['z'] > 2000), ('matched', h, (h['z'] > 2250) & (h['z'] <= 2750))]:
            if sel.sum() < 3:
                continue
            scores = [metrics(group, arm, sel) for arm in arms]
            result['crust'][name+'_'+label] = scores
            print(name, label, sel.sum(), 'MAE, bias', np.round([[r['mae'], r['bias']] for r in scores], 2).tolist())
    for baseline in (arms[0], *arms[2:]):
        paired_score = (paired(full, tag, baseline) if tag == 'arc'
                        else local_bootstrap(full['usgs_na'], tag, baseline))
        result[baseline] = paired_score
        print('Effect vs', baseline, paired_score)
    for key, alt in [('sam_pts', 'sam_pts_local'), ('sam_grid', 'sam_grid_sea')]:
        result[key], _ = compare(groups, fields, key, alt)
    (OUT/f'{tag}-scores.json').write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    grid = CubeSphere(217)
    for case in ('arc', 'dated', 'isotope', 'slab'):
        assess(grid, case)
