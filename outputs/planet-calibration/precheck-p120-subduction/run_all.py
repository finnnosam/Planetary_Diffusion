r"""Pass 120: the six crust_budget_sub.py replays (development seeds 1001-1006), all at once, two threads each. Run from the
repo root:  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p120-subduction\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'


def one(seed):
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{seed}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'crust_budget_sub.py'), '--seed', str(seed), '--out', str(OUT)],
                           stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(6) as ex:
        codes = list(ex.map(one, range(1001, 1007)))
    print('done', codes)
