"""Pass 162: run belt_budget.py on the three arms x development seeds, nine at a time (two Numba threads each).
  python run_all.py [workers]"""
import os, sys, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path('outputs/planet-calibration/precheck-p162-belts')
DEF = Path('outputs/planet-calibration/sweep-20261207-121816/merge_weld-shares_thermal_water_rule-below')
D = Path('outputs/planet-calibration/sweep-20261207-154329/crust_density_rule-uniform_eclogite_thick_m-72040')
SEEDS = (1001, 1002, 1003, 1004, 1005, 1006)
JOBS = ([('default', DEF, s, []) for s in SEEDS]+[('D', D, s, []) for s in SEEDS]
        + [('local', DEF, s, ['thickening_local_isostasy=True']) for s in SEEDS])


def run(job):
    arm, ref, s, over = job
    out = HERE/f'{arm}-{s}.npz'
    if out.exists():
        return f'{arm} {s}: exists'
    env = {**os.environ, 'NUMBA_NUM_THREADS': '2'}
    t = time.time()
    with open(HERE/f'{arm}-{s}.log', 'w') as f:
        r = subprocess.run([sys.executable, '-u', str(HERE/'belt_budget.py'), str(ref/f'seed{s}'), str(out), *over],
                           stdout=f, stderr=subprocess.STDOUT, env=env)
    msg = f'{arm} {s}: exit {r.returncode}, {(time.time()-t)/60:.1f} min'
    print(msg, flush=True)
    return msg


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    with ThreadPoolExecutor(n) as ex:
        list(ex.map(run, JOBS))
    print('all done', flush=True)
