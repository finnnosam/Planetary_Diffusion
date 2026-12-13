"""Use the verified late control branches and the complete prescribed replay without advancing an alternative."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts import earth_forced
from placement import KINDS, inspect

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'precheck-p202-free-merge'))
from incidence import BASE, branch, check

STOPS = [130, 85, 51]
SEEDS = list(range(1001, 1007))


def replay(source, key):
    rows = []

    def observe(sim, *args, **kwargs):
        inspect(sim, rows, *args, **kwargs)

    if key in STOPS:
        with patch.object(PlateSim, '_update_rasters', observe):
            earth_forced.verify(source, 'complete', key, key-10)
        assert [r['age'] for r in rows] == list(range(key-1, key-11, -1))
    else:
        assert key in SEEDS
        sim = branch(source, key)
        archive = BASE/f'seed{key}/snapshots'
        control = json.loads((source/f'audit-{key}.json').read_text())['steps']
        with patch.object(PlateSim, '_update_rasters', observe):
            for age in range(40, -1, -1):
                if age < 40:
                    sim.step()
                st = sim.state()
                old = control[249-age]
                assert old['t'] == sim.t == -age
                assert st['elevation_m'].max() == old['peak'] and st['crust_thickness_m'].min() == old['minimum']
                if age < 40:
                    assert sim.z_last.max() == old['before']
                if age % 5 == 0:
                    with np.load(archive/f't{sim.t:+07.1f}.npz') as saved:
                        check(saved, st, key)
                    print('matched', key, age, flush=True)
        assert [r['age'] for r in rows] == list(range(39, -1, -1))
    (HERE/f'events-{key}.json').write_text(json.dumps(rows, allow_nan=False, default=int))
    print('verified', key, len(rows), flush=True)


def summary(population, verbose=True):
    rows = [r for key in population for r in json.loads((HERE/f'events-{key}.json').read_text())]
    deposits = [(r['age'], p) for r in rows for p in r['deposits']]
    volume = sum(p['volume'] for _, p in deposits)
    np.testing.assert_allclose(volume, sum(r['eligible'] for r in rows), rtol=1.e-10, atol=0.)
    print(population, 'steps', len(rows), 'batches', len(deposits))
    if verbose:
        for name in ('offered', 'gaps', 'ocean', 'converted', 'eligible'):
            print(name, sum(r[name] for r in rows)/1.e9)
        print('fallback', sum(p['missing'] for _, p in deposits), 'of', sum(p['cells'] for _, p in deposits),
              'volume', sum(p['fallback'] for _, p in deposits)/1.e9)
    readings = {}
    for kind in KINDS:
        items = [p[kind] for _, p in deposits]
        arg = np.argmax([v['peak'] for v in items])
        peak = items[arg]
        age, batch = deposits[arg]
        distance = sum(v['cost'] for v in items)/volume
        deep, lost, moved = (sum(v[k] for v in items)/1.e9 for k in ('depth_volume', 'lost', 'moved'))
        readings[kind] = (peak['peak'], deep, lost, distance)
        if verbose:
            print(kind, 'peak', peak['peak'], 'at', age, batch['plate'], peak['node'], 'readers', peak['readers'],
                  'deep nodes', sum(v['deep'] for v in items), 'deep km³', deep,
                  'lost km³', lost, 'reassigned km³', moved, 'travel km', distance)
    if not verbose:
        print('peak m, deep and lost km³', [list(map(round, values[:3])) for values in readings.values()])
    return readings


def decide():
    individual = [summary([seed], False) for seed in SEEDS]
    dev, earth = summary(SEEDS), summary(STOPS)
    spacing = np.sqrt(CubeSphere(217).area.mean())/1.e3
    for kind in KINDS[1:]:
        count = sum(a[kind][1] < a['nearest'][1] for a in individual)
        checks = [count >= 4, dev[kind][2] <= dev['nearest'][2]]
        for a in (dev, earth):
            high, deep, _, distance = a[kind]
            checks.extend([high < a['nearest'][0], deep < a['nearest'][1], distance < spacing])
        print(kind, 'wins', count, 'checks', checks, 'advance', all(checks))


if __name__ == '__main__':
    if sys.argv[1] == '--read':
        decide()
    else:
        source = Path(sys.argv[1])
        keys = STOPS if sys.argv[2] == 'earth' else SEEDS
        if len(sys.argv) > 3:
            with ProcessPoolExecutor(int(sys.argv[3])) as pool:
                tasks = [pool.submit(replay, source, k) for k in keys]
                for job in tasks:
                    job.result()
        else:
            for k in keys:
                replay(source, k)
        summary(keys)
