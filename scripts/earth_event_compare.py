"""Matched comparisons at the control's moving locations and at fixed geographic endpoints."""
import argparse
import json

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_drift import snapshot
from scripts.earth_event_atlas import boxes, coords, endpoint, largest, low, main_water, references, save
from scripts.earth_event_branch import EVENTS
from scripts.earth_event_paths import history, surfaces
from scripts.earth_event_replay import OUT, ROOT, SEGMENTS


def check_departure(age, path):
    with np.load(path) as d, np.load(history(age)) as control:
        for k in set(d.files) & set(control.files):
            np.testing.assert_array_equal(d[k], control[k], err_msg=f'{path} {k}')


def comparisons(g, arms, times):
    with np.load(OUT/'paths.npz') as p:
        j, index, live = p['modern'], p['world'], p['live']
    ref = references(g)[j]
    a = g.area[j]/1e12
    masks = boxes(*coords(g.xyz[j]))
    rows = []
    for t in times:
        w = index[t]
        for arm, path in arms.items():
            file = history(t) if path is None else path/f'{t:03}.npz'
            if not file.exists():
                continue
            with np.load(file) as d:
                z, spill = surfaces(g, d)
                sea = float(d['sea_level_m'])
                main = main_water(z, g)
                marine = np.where((z <= 0) & (spill > 0), spill, z)
                fields = {k: d[k][w] for k in ('continental', 'crust_thickness_m', 'sediment_m',
                                                'dynamic_topography_m', 'thermal', 'sediment_bulk_m')}
            for name, box in masks.items():
                m = live[t] & box
                q = m & low(ref)
                high = m & (ref > 200)
                r = dict(age=t, arm=arm, region=name, area=a[q].sum(), sea=sea,
                         z=np.average(z[w[q]], weights=a[q]), high_z=np.average(z[w[high]], weights=a[high]),
                         main=a[q & main[w]].sum())
                for k, v in fields.items():
                    r[k] = np.average(v[q], weights=a[q])
                for mode, v in [('raw', z), ('marine', marine)]:
                    r[mode+'_wet'] = a[q & (v[w] <= 0)].sum()
                    r[mode+'_high_wet'] = a[high & (v[w] <= 0)].sum()
                    r[mode+'_low'] = a[q & low(v[w])].sum()
                    r[mode+'_highland'] = a[q & (v[w] > 500)].sum()
                    # Connectivity on the common modern footprint with original adjacency.
                    select = np.zeros(g.size, bool)
                    select[j[q]] = low(v[w[q]])
                    r[mode+'_largest'] = largest(g, g.area/1e12, select)
                rows.append(r)
    return rows


def compare(ages):
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    for i in range(11):
        with np.load(history(250-i)) as data:
            np.testing.assert_array_equal(reduce_grid(data['elevation_m'][idx], 4),
                                          np.load(ROOT/f'forced/prefix{i}.npy'))
    for t, _ in SEGMENTS:
        check_departure(t, OUT/str(t)/f'{t:03}.npz')
    arms = {'forced': None}
    for age in ages:
        _, end, _, modes = EVENTS[age]
        for mode in sorted(modes):
            path = OUT/f'{mode}-{age}'
            check_departure(age, path/f'{age:03}.npz')
            log = [json.loads(s) for s in (path/'history.jsonl').read_text().splitlines()]
            if [row['t'] for row in log] != list(range(1-age, 1-end)):
                raise ValueError(f'Incomplete branch {path}')
            arms[path.name] = path
    times = set(range(41))
    if 240 in ages:
        times.update(range(205, 241))
    if 200 in ages:
        times.update([200, 199, 198, 195, 185, 145, 144, 143, 142, 141, 140, 130, 114, 90, 60])
    if 170 in ages:
        times.update(range(140, 171))
    if 130 in ages:
        times.update(range(85, 131))
    save(OUT/'branches.csv', comparisons(g, arms, sorted(times, reverse=True)))
    paths = {k: v/'000.npz' for k, v in arms.items() if v and (v/'000.npz').exists()}
    endpoint(g, dict(forced=ROOT/'forced/000.npz', free=snapshot(ROOT/'historical', 0, 0), **paths), OUT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ages', type=int, nargs='*', default=list(EVENTS))
    compare(parser.parse_args().ages)
