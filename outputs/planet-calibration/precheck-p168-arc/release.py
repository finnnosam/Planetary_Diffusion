"""Journal 229. Direct and history effects in the development worlds."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import os
import sys

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo, wmedian
from planet_reviews.crust_review import run_params
sys.path.insert(0, os.getcwd())
from scripts.preview_surface import FrozenSurface


def read(sweep, seed):
    g = CubeSphere(217)
    geo = Geo(g)
    src = sweep/'arc_load_rule-carry'/f'seed{seed}'
    control = sweep/'arc_load_rule-reset'/f'seed{seed}'
    p = run_params(src)
    loading = {s['time_myr']: s['loading_sea_level_m'] for s in json.loads((src/'stats.json').read_text())['series']}
    rows = []
    for t in range(-40, 1, 5):
        tag = f't{t:+07.1f}.npz'
        with np.load(src/'snapshots'/tag) as d:
            snap = {k: d[k] for k in ('time_myr', 'sea_level_m', 'continental', 'crust_thickness_m',
                                       'sediment_m', 'dynamic_topography_m', 'lithosphere_age_myr',
                                       'ocean_age_myr', 'elevation_m')}
        with np.load(src/'arc_load'/tag) as data:
            support = snap['arc_load'] = data['arc_load']
        s = FrozenSurface(g, snap, p)
        kept, _, error = s.baseline(snap, loading[t])
        s.p = dict(p, arc_load_rule='reset')
        released, _, sea = s.surface()
        with np.load(control/'snapshots'/tag) as d:
            old = d['elevation_m'].astype(float)
            sea0 = d['sea_level_m']
        high = kept >= 2000.
        row = dict(error=error, supported=g.area[support > 0].sum()/1e12,
                   support_km3=g.area@support/1e9,
                   high_share=100*g.area[high & (support > 0)].sum()/g.area[high].sum())
        for name, z, level in [('old', old, sea0), ('released', released, sea), ('kept', kept, snap['sea_level_m'])]:
            scores = geo.measures(z)
            row[name+'_sea'] = float(level)
            row[name+'_median'] = wmedian(z[z > 0], g.area[z > 0])
            for k in ('land', 'lowflat4', 'low_far300', 'islands', 'crossings', 'high2', 'high4', 'small_islands'):
                row[name+'_'+k] = scores[k]
        rows.append(row)
    return {k: (np.max if k == 'error' else np.mean)([r[k] for r in rows]) for k in rows[0]}


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '2'
    with ProcessPoolExecutor(2) as pool:
        data = list(pool.map(read, [Path(sys.argv[1])]*6, range(1001, 1007)))
    for k in ('error', 'supported', 'support_km3', 'high_share'):
        x = [r[k] for r in data]
        print(k, np.mean(x).round(4), np.round(x, 4))
    print('metric             old   released     kept    direct   history     individual direct effects')
    for k in data[0]:
        if k.startswith('old_'):
            old, release, kept = [np.array([r[name+k[3:]] for r in data]) for name in ('old', 'released', 'kept')]
            print(f'{k[4:]:15}', *(f'{x.mean():8.4f}' for x in (old, release, kept, kept-release, release-old)),
                  np.round(kept-release, 3))
