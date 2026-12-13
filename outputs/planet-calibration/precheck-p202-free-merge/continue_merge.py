"""Continue the mature development states with and without exposed share redistribution."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys
from unittest.mock import patch

import numpy as np

from incidence import BASE, branch, check, exposed


def run(cache, seed, change):
    sim = branch(cache, seed)
    audit = json.loads((cache/f'audit-{seed}.json').read_text())
    proposals = json.loads(Path(__file__).with_name('incidence.json').read_text())[str(seed)]
    start = proposals[0]['age']
    steps, events = [], []
    src = BASE/f'seed{seed}/snapshots'
    shares, join, erode = sim._merge_shares, sim.merge, sim._erode

    def apply(small, k, j, free, big):
        sh, take = shares(small, k, j, free, big)
        if change:
            record = exposed(sim, small, k, j, big, sh, 'dual')
            if len(events) == 1:
                assert record == proposals[0]['dual']
            if record:
                events[-1].update(record)
        return sh, take

    def merge(big, small):
        r = dict(t=int(sim.t), plates=[big.id, small.id])
        events.append(r)
        v, s = sim.continental_volume(), sim.continental_sediment_volume()
        join(big, small)
        r.update(after=float(big.thick[big.mask].max(initial=0.)),
                 residual=max(abs(sim.continental_volume()/v-1.), abs(sim.continental_sediment_volume()/s-1.)))
        assert r['residual'] < 1.e-6

    def surface(thick):
        cut, deposit = erode(thick)
        z = sim.z_last
        area = sim.g.area
        steps[-1].update(before=float(z.max()), cut=float(-cut.min()),
                         eroded=float(-np.minimum(cut, 0.)@area/1.e9),
                         excess=float(np.maximum(z-8850., 0.)@area/1.e9))
        return cut, deposit

    with patch.object(sim, 'merge', merge), patch.object(sim, '_merge_shares', apply), patch.object(sim, '_erode', surface):
        for age in range(40, -1, -1):
            if age < 40:
                steps.append(dict(t=-age))
                sim.step()
            st = sim.state()
            if age < 40:
                steps[-1].update(peak=float(st['elevation_m'].max()),
                                 minimum=float(st['crust_thickness_m'].min()))
                if not change or age > start:
                    assert all(steps[-1][k] == v for k, v in audit['steps'][249-age].items())
            if (not change or age > start) and age % 5 == 0:
                with np.load(src/f't{sim.t:+07.1f}.npz') as data:
                    check(data, st, seed)
            if age % 10 == 0:
                print(seed, 'dual' if change else 'reference', age, len(events), flush=True)
    assert events[0]['t'] == -start
    if not change:
        ref = [r for r in audit['merges'] if r['t'] > -40]
        assert all(all(a[k] == b[k] for k in ('t', 'plates', 'after')) for a, b in zip(ref, events, strict=True))
    return dict(steps=steps, events=events, first=start)


def pair(cache, seed):
    path = Path(__file__).with_name(f'branch-{seed}.json')
    data = [run(cache, seed, flag) for flag in (False, True)]
    path.write_text(json.dumps(data, allow_nan=False, default=int))


def read():
    trials = [json.loads(Path(__file__).with_name(f'branch-{s}.json').read_text()) for s in range(1001, 1007)]
    for i in (0, 1):
        print(('reference', 'dual')[i])
        groups = [trial[i] for trial in trials]
        events = [e for g in groups for e in g['events']]
        rows = [r for g in groups for r in g['steps']]
        assert len(rows) == 240
        print(len(events), 'mergers, peak host', max(e['after'] for e in events), 'residual', max(e['residual'] for e in events))
        print('high, cut, final, minimum', *(max(r[k] for r in rows) for k in ('before', 'cut', 'peak')),
              min(r['minimum'] for r in rows))
        if i:
            total = sum(e.get('area_km2', 0.) for e in events)
            print('travel km, underthrust km²', sum(e['area_km2']*e['travel_km'] for e in events if 'area_km2' in e)/total,
                  sum(e.get('under_km2', 0.) for e in events))
        for field in ('excess', 'eroded'):
            print(field, 'total', sum(r[field] for r in rows),
                  'by seed', [round(sum(r[field] for r in g['steps'])) for g in groups])
        for field in ('before', 'excess', 'eroded'):
            print('first', field, [round(g['steps'][40-g['first']][field]) for g in groups])
    for seed, (a, b) in enumerate(trials, 1001):
        seq = lambda group: [(r['t'], r['plates']) for r in group['events']]
        print(seed, 'mergers', len(a['events']), len(b['events']), 'same', seq(a) == seq(b))


if __name__ == '__main__':
    if sys.argv[1] != '--read':
        with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
            jobs = [pool.submit(pair, Path(sys.argv[1]), seed) for seed in range(1001, 1007)]
            for job in jobs:
                job.result()
    read()
