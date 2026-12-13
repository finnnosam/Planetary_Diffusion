"""Compare thermal predictions with LAB estimates, continental heat flow and seismic crust."""
import argparse
import csv
import json

import numpy as np

from planet_earth.crust1 import crust1_cell
from planet_earth.heat_flow import cell_medians
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.lithosphere import HOGGARD_SL2013SV
from track_columns import ROOT
from predict import OUT, REF
from score import matches, metrics, paired, PRIMARY
from matched import compare

ARMS = ('zero', 'cooling', 'placed', 'shifted')


def maps(g):
    lat = np.degrees(np.arcsin(g.xyz[:, 2]))
    lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    for name in ('3D2015-07Sv', 'CAM2016', 'SL2013sv', 'SLNAAFSA'):
        table = np.loadtxt(DATA.joinpath(*HOGGARD_SL2013SV[:-2], name, name+'.csv'), delimiter=',')
        grid = np.full((361, 720), np.nan)
        grid[np.rint((90-table[:, 1])*2).astype(int), np.rint(table[:, 0]*2).astype(int)%720] = table[:, 2]
        yield name, grid[np.rint((90-lat)*2).astype(int), np.rint((lon%360)*2).astype(int)%720]


def rank(x):
    _, inv, n = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(n)-n/2)[inv]


def heat_check(g, mask, fields):
    heat, count = cell_medians()
    cell = crust1_cell(g)[mask]
    area = np.bincount(cell, g.area[mask], minlength=len(heat))
    good = (area > 0) & np.isfinite(heat)
    print('Heat cells and parents', good.sum(), count[good].sum())
    results = {}
    for name, v in fields.items():
        means = np.bincount(cell, g.area[mask]*v[mask], minlength=len(heat))[good]/area[good]
        results[name] = float(np.corrcoef(rank(means), rank(heat[good]))[0, 1])
    print('Heat correlations', {k: round(v, 3) for k, v in results.items()})
    return results


def thermal(g, t, lab, prefix):
    common = t['land'] & np.all([np.isfinite(v) & (v > 0) for v in lab.values()], axis=0)
    active = t['strain'] > 1e-10
    print('Common area fraction, strained fraction, gap fraction',
          g.area[common].sum()/g.area[t['land']].sum(),
          *[np.average(m[common], weights=g.area[common]) for m in (active, t['gaps'] > 0)])
    rows = []
    for label, mask in [('land', common), ('stable low', common & ~active & (t['z'] <= 500)),
                        ('high', common & (t['z'] > 2000)), ('strained', common & active),
                        ('no gaps', common & (t['gaps'] == 0))]:
        a = g.area[mask]
        print(label, round(a.sum()/1e12, 2), 'million km2, strained', round(np.average(active[mask], weights=a), 3))
        for k, v in lab.items():
            err = {arm: np.average(abs(v[mask]-t[arm][mask]), weights=a) for arm in ARMS}
            rows.append(dict(mask=label, product=k, **err))
            print(' ', k, np.round(list(err.values()), 2))
    write(prefix+'thermal.csv', rows)
    return heat_check(g, common, {**lab, **{a: t[a] for a in ARMS}})


def write(name, rows):
    with (ROOT/name).open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mean', action='store_true', help='Use the distance-conditional mean experiment')
    prefix = 'mean-' if parser.parse_args().mean else ''
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as data:
        t = dict(data)
    lab = dict(maps(g))
    print('Arm order', ARMS)
    pred = dict(z=t['z'], land=t['land'])
    for arm in ARMS:
        tag = prefix if arm != 'zero' else ''
        with np.load(ROOT/f'{tag}{arm}.npz') as data:
            pred[arm] = data['crust']
            if tag:
                t[arm] = data['thermal']
    summary = dict(heat_r=thermal(g, t, lab, prefix))
    with np.load(REF/'moho-independent-n217.npz') as obs:
        full = dict(matches(g, pred, obs, ARMS))
        stable = t['land'] & (t['strain'] <= 1e-10) & (t['z'] <= 500)
        low = dict(matches(g, dict(pred, land=stable), obs, ARMS))
        with np.load(OUT/'predictions.npz') as old:
            exact = t['land'].copy()
            for arm in ('random', 'zero', 'ocean'):
                exact &= abs(old[arm+'_elevation']-t['z']) <= 10
        extended = dict(pred, land=exact, active=(t['strain'] > 1e-10).astype(float),
                        net=t['net'], **lab, **{'L_'+a: t[a] for a in ARMS})
        fields = ['z', 'h', *ARMS, 'active', 'net', *lab, *['L_'+a for a in ARMS]]
        high = dict(matches(g, extended, obs, fields[2:]))
    rows = []
    for k in PRIMARY:
        for band, group in [('land', full[k]), ('stable low', low[k]), ('high', full[k])]:
            keep = group['z'] > (2000 if band == 'high' else 0)
            if keep.sum() < 3:
                continue
            print(k, band, keep.sum(), end=' ')
            for arm in ARMS:
                r = metrics(group, arm, keep)
                rows.append(dict(source=k, band=band, arm=arm, **r))
                print(round(r['mae'], 2), end=' ')
            print()
    write(prefix+'crust.csv', rows)
    summary['paired'] = {b: paired(full, 'placed', b) for b in ('cooling', 'shifted', 'zero')}
    print(summary['paired'])
    for key, alt in [('sam_pts', 'sam_pts_local'), ('sam_grid', 'sam_grid_sea')]:
        summary[key], _ = compare(high, fields, key, alt)
    (ROOT/(prefix+'scores.json')).write_text(json.dumps(summary, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    main()
