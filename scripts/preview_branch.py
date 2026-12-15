"""Development-only interventions on mature moving plates at n=217.

Build once with --build PATH_TO_CONTROL_ARM. This runs the first 210 Myr, saves
a private checkpoint, then verifies every field of all nine late reference saves
after restoring it. Use --cache PATH_TO_PREVIEW --arm arc_load_rule=carry for
a new 40 Myr experiment. Only new conversions get an arc load.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from planet_reviews.geography import Geo
from planet_tectonics.plates import PARAMS, PlateSim
from scripts.plate_checkpoint import save, restore
from scripts.preview_plates import DEVELOPMENT, METRICS, WARNING, comparison, measure, output_folder, overrides, run_group
from scripts.preview_surface import EROSION_KEYS

# Only settings read each step, with no change to the objects built at initialization.
ALLOWED = EROSION_KEYS | {'arc_load_rule', 'arc_H_ocean_m', 'mantle_water_rule', 'thermal_water_rule',
                          'flow_slope', 'crust_density_rule', 'thickening_local_isostasy'}


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def check(saved, st, seed):
    if set(saved) != set(st):
        raise ValueError(f'Seed {seed} field names differ')
    for key, value in st.items():
        x = saved[key]
        if x.dtype != np.asarray(value).dtype or not np.array_equal(x, value, equal_nan=True):
            raise ValueError(f"Seed {seed} at {st['time_myr']} Myr differs on {key}")


def reference(folder, seed):
    src = folder/f'seed{seed}'
    stats = json.loads((src/'stats.json').read_text())
    if stats['seed'] != seed or stats['n'] != 217 or stats['years'] != 250:
        raise ValueError(f'Need a full production run for seed {seed}')
    params = run_params(src)
    # Normalize tuples to lists from older JSON files.
    if json.loads(json.dumps(params)) != json.loads(json.dumps(dict(PARAMS, threads=2))):
        raise ValueError(f'Seed {seed} does not match the current defaults')
    return src/'snapshots'


def simulate(seed, cache, source, years, changes):
    start = perf_counter()
    src = reference(source, seed)
    path = cache/f'seed{seed}.npz'
    building = changes is None
    verify = building or all(PARAMS[k] == v for k, v in changes.items())
    if building:
        sim = PlateSim(CubeSphere(217), seed=seed, params={'threads': 2})
        sim.run(210)
        save(sim, path)
        print(f'  Seed {seed} checkpoint saved, verifying the final 40 Myr', flush=True)
        del sim
    else:
        info = json.loads((cache/f'seed{seed}.json').read_text())
        if digest(path) != info['sha256']:
            raise ValueError(f'Seed {seed} checkpoint changed')
    saved_at = perf_counter()
    sim = restore(path, 217, seed, 2)
    if sim.t != -40.:
        raise ValueError('Expected a checkpoint at -40 Myr')
    g, rows, control = sim.g, [], []
    geo = Geo(g)
    peak = -np.inf
    for step in range(years+1):
        if step:
            sim.step()
        st = sim.state()
        peak = max(peak, float(st['elevation_m'].max()))
        if not np.isfinite(st['elevation_m']).all() or not np.isfinite(st['crust_thickness_m']).all():
            raise ValueError(f'Nonfinite values in seed {seed} at {sim.t}')
        if step % 5:
            continue
        with np.load(src/f't{sim.t:+07.1f}.npz') as saved:
            if verify or step == 0:
                check(saved, st, seed)
            if step:
                control.append(measure(geo, saved))
                agree = g.area[saved['continental'] == st['continental']].sum()/g.area.sum()
                rows.append(dict(time_myr=sim.t, same_crust=agree, **measure(geo, st)))
            elif not building:
                sim.p.update(changes)
    if building:
        (cache/f'seed{seed}.json').write_text(json.dumps(dict(sha256=digest(path), fields=len(st))))
    def mean(samples):
        return {k: float(np.mean([r[k] for r in samples])) for k in METRICS}
    return dict(seed=seed, seconds=perf_counter()-start, build_seconds=saved_at-start if building else 0.,
                verified_saves=(years//5+1 if verify else 1), margin_budget=sim.margin_budget,
                samples=rows, control_samples=control, mean=mean(rows), control=mean(control), peak_m=peak)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--build', type=Path, help='Saved control arm (development 1001–1006) or latest defaults arm')
    mode.add_argument('--cache', type=Path, help='Verified preview folder from --build, or latest')
    parser.add_argument('--arm', action='append', default=[])
    parser.add_argument('--workers', type=int, choices=range(1, 7), default=6)
    parser.add_argument('--years', type=int, choices=range(5, 41, 5), default=40)
    args = parser.parse_args(argv)
    if args.build and (args.arm or args.years != 40):
        parser.error('Build verifies the full 40 Myr before any experiments')
    if args.cache and not args.arm:
        parser.error('Supply at least one --arm KEY=VALUE')
    try:
        arms = [overrides(x) for x in args.arm]
    except (KeyError, ValueError) as exc:
        parser.error(str(exc))
    for arm in arms:
        if not set(arm) <= ALLOWED or (arm.get('arc_load_rule') == 'carry' and arm.get('thickening_local_isostasy')):
            parser.error('Unsupported combination. Available keys: '+', '.join(sorted(ALLOWED)))
        if arm.get('arc_load_rule', 'reset') not in ('reset', 'carry'):
            parser.error("arc_load_rule must be 'reset' or 'carry'")
    os.environ['NUMBA_NUM_THREADS'] = '2'
    if args.cache:
        if args.cache == Path('latest'):
            latest = max((OUTPUTS/'planet-calibration').glob('preview-*/verified.json'), default=None)
            if latest is None:
                parser.error('No verified branch cache. Use --build PATH_TO_CONTROL_ARM once.')
            args.cache = latest.parent
        print('Using', args.cache, flush=True)
        source = Path(json.loads((args.cache/'verified.json').read_text())['source'])
    elif args.build == Path('latest'):
        tag = 'defaults'
        source = max((OUTPUTS/'planet-calibration').glob('sweep-*/'+tag), default=None)
        if source is None:
            parser.error(f'No {tag} development arm yet. Supply a matching control path to --build.')
        source = source.resolve()
    else:
        source = args.build.resolve()
    for seed in DEVELOPMENT:
        reference(source, seed)
    out = output_folder()
    cache = args.cache or out
    print(WARNING, out, flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for i, arm in enumerate(arms or [None]):
            start = perf_counter()
            rows = run_group(pool, simulate, DEVELOPMENT, cache, source, args.years, arm)
            elapsed = perf_counter()-start
            data = dict(warning=WARNING, source=str(source), cache=str(cache.resolve()), seconds=elapsed,
                        workers=args.workers, years=args.years, params=arm, rows=rows)
            (out/f'branch-{i}.json').write_text(json.dumps(data, indent=2, allow_nan=False))
            print(f'{arm or "Build and verify"} took {elapsed:.1f}s', flush=True)
            if arm is None:
                (out/'verified.json').write_text(json.dumps(dict(source=str(source))))
                print('All fields matched at nine saves on all six worlds.', flush=True)
            else:
                summary = comparison([dict(seed=r['seed'], mean=r['control']) for r in rows], rows)
                if max(r['peak_m'] for r in rows) > 8850:
                    summary = 'WARNING: peak exceeds 8,850 m. Do not trust this preview.\n'+summary
                (out/f'branch-{i}.txt').write_text(summary+'\n')
                print(summary, flush=True)


if __name__ == '__main__':
    main()
