"""Development experiments on initial conditions. Private compact saves only."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from datetime import datetime
from pathlib import Path
from time import perf_counter

import numpy as np

from planet_grid.paths import OUTPUTS
from scripts.earth_drift import AGES, REFERENCE, SEEDS, snapshot
from scripts.plate_checkpoint import restore
from scripts.preview_branch import check, digest, reference

ROOT = OUTPUTS/'plate-origins-170'
FIELDS = ('elevation_m', 'continental', 'plate_id', 'crust_thickness_m', 'ocean_age_myr')


def warm(cache, seed):
    if Path(json.loads((cache/'verified.json').read_text())['source']).resolve() != REFERENCE.resolve():
        raise ValueError('Unexpected development history')
    src = reference(REFERENCE, seed)
    path = cache/f'seed{seed}.npz'
    if digest(path) != json.loads(path.with_suffix('.json').read_text())['sha256']:
        raise ValueError('Changed checkpoint')
    sim = restore(path, 217, seed, 2)
    if sim.t != -40.:
        raise ValueError('Expected a mature checkpoint')
    for i in range(9):
        if i:
            sim.run(5)
        with np.load(src/f't{sim.t:+07.1f}.npz') as saved:
            check(saved, sim.state(), seed)
    if sim.t != 0:
        raise ValueError('Unexpected history length')
    # The rift table alone reads t_start. Replay the same schedule in both windows.
    sim.t_start = sim.t
    return sim


def monitor(sim, st):
    z, thick = st['elevation_m'], st['crust_thickness_m']
    if not (np.isfinite(z).all() and np.isfinite(thick).all() and z.min() < 0 < z.max() and thick.min() >= 0):
        raise ValueError(f'Invalid column at {sim.t}, min thickness {thick.min()}, elevation {z.min()}..{z.max()}')
    c, a = st['continental'], sim.g.area
    return dict(t=sim.t, peak=float(z.max()), minimum=float(thick.min()), plates=len(sim.plates),
                land=float(a[z > 0].sum()/a.sum()), continent=float(a[c].sum()/a.sum()),
                volume_km3=float(a[c]@thick[c]/1e9))


def erosion_peak(sim, state):
    """Keep the height before the surface step even when erosion hides it in the saved map."""
    if not sim.p['erosion'] or not hasattr(sim, 'z_last'):
        return {}
    i = int(np.argmax(sim.z_last))
    return dict(before_erosion=dict(node=i, peak_m=float(sim.z_last[i]),
                                    committed_m=float(state['elevation_m'][i])))


def record(sim, arm, seed, meta, *, progress=False):
    folder = arm/f'seed{seed}'
    (folder/'snapshots').mkdir(parents=True, exist_ok=False)
    start = sim.t
    rows = []
    count = len(sim.events)
    with (folder/'progress.txt').open('x') as log:
        for step in range(251):
            if step:
                sim.step()
            st = sim.state()
            rows.append(dict(**monitor(sim, st), **(erosion_peak(sim, st) if step else {})))
            age = 250-step
            if age in AGES:
                path = snapshot(arm, seed, age)
                np.savez_compressed(path, **{k: st[k] for k in FIELDS}, time_myr=-age, solver_time_myr=sim.t)
                path.with_name(path.stem+'-plates.json').write_text(json.dumps(sim.plate_table()))
                print(step, rows[-1], file=log, flush=True)
                if progress:
                    print(f"{age:3} Ma   land {rows[-1]['land']:.1%}   peak {rows[-1]['peak']:.0f} m", flush=True)
    stats = dict(seed=seed, solver_start=start, series=rows, events=sim.events[count:],
                 margin_budget=sim.margin_budget, **meta)
    (folder/'history.json').write_text(json.dumps(stats, allow_nan=False))
    return max(r['peak'] for r in rows)


def worker(kind, root, seed, cache):
    now = perf_counter()
    if kind == 'warm':
        sim = warm(cache, seed)
        meta = dict(verified=9, source=str(cache))
    else:
        from scripts.historical_start import historical
        sim, meta = historical(root/'initial.npz', seed)
        if (root/'relief.npz').exists():
            from scripts.earth_relief import restore
            meta['relief'] = restore(root, sim)
    peak = record(sim, root/kind, seed, meta)
    return seed, peak, perf_counter()-now


def execute(kind, root, seeds, cache, workers):
    with ProcessPoolExecutor(workers) as pool:
        tasks = [pool.submit(worker, kind, root, seed, cache) for seed in seeds]
        for task in as_completed(tasks):
            seed, peak, seconds = task.result()
            print(kind, seed, 'peak', peak, 'seconds', round(seconds, 1), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kind', choices=['warm', 'historical', 'all'])
    parser.add_argument('--cache', type=Path)
    parser.add_argument('--independent', action='store_true', help='Reproduce the original independent starts in all mode')
    parser.add_argument('--out', type=Path)
    parser.add_argument('--workers', type=int, default=6, choices=range(1, 8))
    parser.add_argument('--members', type=int, choices=range(7), nargs='+', help='Historical members only')
    args = parser.parse_args()
    if args.independent and args.kind != 'all':
        parser.error('Existing folders determine their own historical starting conditions')
    os.environ['NUMBA_NUM_THREADS'] = '2'
    if args.kind != 'historical' and not args.cache:
        latest = max((OUTPUTS/'planet-calibration').glob('preview-*/verified.json'), default=None)
        if latest is None:
            parser.error('Run Branch Preview.cmd build once to verify the six development histories.')
        args.cache = latest.parent
    if args.members and (args.kind != 'historical' or len(set(args.members)) != len(args.members)):
        parser.error('Choose distinct members for the historical experiment')
    if args.kind == 'all':
        from scripts.historical_start import historical, prepare
        from scripts.earth_history import build as atlas, read_earth
        from scripts.earth_relief import infer, save
        from scripts.origin_report import build

        out = args.out or OUTPUTS/datetime.now().strftime('plate-origins-%Y%m%d-%H%M%S')
        out.mkdir(parents=True, exist_ok=False)
        print(out, flush=True)
        prepare(out/'initial.npz')
        if not args.independent:
            sim, _ = historical(out/'initial.npz', 0)
            save(out, *infer(sim, read_earth(250), spatial=True))
            del sim
        atlas(REFERENCE, out/'reference')
        execute('warm', out, SEEDS, args.cache, args.workers)
        execute('historical', out, range(7), None, args.workers)
        build(out, out/'reference')
    else:
        seeds = SEEDS if args.kind == 'warm' else (args.members or range(7))
        execute(args.kind, args.out or ROOT, seeds, args.cache, args.workers)


if __name__ == '__main__':
    main()
