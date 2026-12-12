"""Fast development-only plate experiments. Never emits a production sweep or ranks a winner.

  python -m scripts.preview_plates --arm flow_slope=column
  python -m scripts.preview_plates --n 128 --years 40 --seeds 1001,1002
  python -m scripts.preview_plates --arm water_load_rule=column --arm flow_slope=column

Each --arm is a set of comma-separated changes to the default. The default runs first.
Short runs start at -250 Myr and stop early. Compare signs within a grid only.
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from time import perf_counter

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo
from planet_tectonics.plates import PARAMS, PlateSim

DEVELOPMENT = tuple(range(1001, 1007))
METRICS = ('land', 'islands', 'crossings', 'lowflat4', 'low_far300', 'high2', 'high4', 'largest_high4', 'root65')
WARNING = 'Development preview only. Compare within a grid. Full sweeps decide adoption.'


def output_folder():
    out = OUTPUTS/'planet-calibration'/datetime.now().strftime('preview-%Y%m%d-%H%M%S-%f')
    out.mkdir(parents=True)
    return out


def overrides(spec):
    changes = {}
    for item in spec.split(','):
        key, _, value = item.partition('=')
        if key not in PARAMS or key in ('threads', 'dt_myr') or key in changes or not value:
            raise ValueError(f'Invalid or repeated parameter {item!r}')
        kind = type(PARAMS[key])
        if kind is bool:
            valid = {'true': True, 'false': False, '1': True, '0': False}
            if value.lower() not in valid:
                raise ValueError(f'Expected a boolean for {key}')
            changes[key] = valid[value.lower()]
        elif kind in (str, int, float):
            changes[key] = kind(value)
            if kind is float and not np.isfinite(changes[key]):
                raise ValueError(f'Nonfinite parameter {key}')
        else:
            raise ValueError(f'{key} needs a scalar default')
    return changes


def measure(geo, st):
    z = np.asarray(st['elevation_m'], float)
    t = st['crust_thickness_m']
    if not (np.isfinite(z).all() and np.isfinite(t).all() and np.any(z > 0) and np.any(z <= 0)):
        raise ValueError('Invalid elevation, thickness or land mask')
    values = geo.measures(z)
    values['root65'] = float(geo.g.area[st['continental'] & (t >= 65000.)].sum()/1e12)
    return {k: values[k] for k in METRICS}


def simulate(seed, n, years, changes):
    start = perf_counter()
    g = CubeSphere(n)
    geo = Geo(g)
    sim = PlateSim(g, seed=seed, t0=-250., params=dict(changes, threads=2))
    rows = []
    peak = -np.inf
    for i in range(years+1):
        if i:
            sim.step()
        st = sim.state()
        z = st['elevation_m']
        if not (np.isfinite(z).all() and np.isfinite(st['crust_thickness_m']).all()):
            raise ValueError(f'Nonfinite surface or crust on seed {seed} at {sim.t}')
        peak = max(peak, float(z.max()))
        if years-i <= 40 and (years-i) % 5 == 0:
            rows.append({'time_myr': sim.t, **measure(geo, st)})
    return dict(seed=seed, seconds=perf_counter()-start, peak_m=peak, samples=rows,
                mean={k: float(np.mean([row[k] for row in rows])) for k in METRICS})


def comparison(control, arm):
    if [r['seed'] for r in control] != [r['seed'] for r in arm]:
        raise ValueError('Expected matching seeds in the same order')
    lines = ['metric             control       arm     change     per-seed change']
    for key in METRICS:
        a, b = [np.array([r['mean'][key] for r in rows]) for rows in (control, arm)]
        delta = ' '.join(f'{d:+.3g}' for d in b-a)
        lines.append(f'{key:16s} {a.mean():9.4f} {b.mean():9.4f} {(b-a).mean():+10.4f}    {delta}')
    return '\n'.join(lines)


def run_group(pool, func, seeds, *args):
    jobs = [pool.submit(func, seed, *args) for seed in seeds]
    for job in as_completed(jobs):
        result = job.result()
        print(f"  Seed {result['seed']} finished in {result['seconds']:.1f}s", flush=True)
    return [job.result() for job in jobs]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--n', type=int, default=96)
    parser.add_argument('--years', type=int, default=250)
    parser.add_argument('--seeds', default=','.join(map(str, DEVELOPMENT)))
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--arm', action='append', default=[])
    a = parser.parse_args(argv)
    try:
        seeds = [int(s) for s in a.seeds.split(',')]
        arms = [{}]+[overrides(spec) for spec in a.arm]
    except (ValueError, KeyError) as exc:
        parser.error(f'Bad seed or setting: {exc}')
    if not set(seeds) <= set(DEVELOPMENT) or len(set(seeds)) != len(seeds):
        parser.error('Use unique development seeds 1001–1006')
    if not 96 <= a.n <= 217 or not 1 <= a.years <= 250 or not 1 <= a.workers <= 6:
        parser.error('Expected n=96..217, years=1..250 and workers=1..6')
    os.environ['NUMBA_NUM_THREADS'] = '2'
    out = output_folder()
    print(WARNING, out, flush=True)
    print(f'n={a.n}, {seeds}, -250 to {a.years-250} Myr. Window ends at the last simulated step.', flush=True)
    with ProcessPoolExecutor(max_workers=min(a.workers, len(seeds))) as pool:
        for index, changes in enumerate(arms):
            start = perf_counter()
            print(f'Group {index}: {changes or "defaults"}', flush=True)
            rows = run_group(pool, simulate, seeds, a.n, a.years, changes)
            elapsed = perf_counter()-start
            data = dict(warning=WARNING, n=a.n, years=a.years, threads=2, params=changes,
                        workers=min(a.workers, len(seeds)), seconds=elapsed, rows=rows)
            (out/f'group-{index}.json').write_text(json.dumps(data, indent=2, allow_nan=False))
            peak = max(r['peak_m'] for r in rows)
            print(f'Group {index} took {elapsed:.1f}s, peak {peak:.0f} m', flush=True)
            if not index:
                control = rows
            summary = comparison(control, rows) if index else '\n'.join(
                f"{key:16s} {np.mean([r['mean'][key] for r in rows]):9.4f}" for key in METRICS)
            if any(r['peak_m'] > 8850 for r in control+rows):
                summary = 'WARNING: peak above 8,850 m in control or trial. Do not trust this preview.\n'+summary
            (out/f'group-{index}.txt').write_text(summary+'\n')
            print(summary, flush=True)


if __name__ == '__main__':
    main()
