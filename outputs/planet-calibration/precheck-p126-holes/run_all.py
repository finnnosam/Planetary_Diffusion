r"""Pass 126: the six hole_trace.py replays (development seeds 1001-1006, today's default) at once, two threads each.
Run from the repo root:  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p126-holes\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'
REF = Path('outputs/planet-calibration/sweep-20261129-105918/merge_hidden-stack')


def one(seed):
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{seed}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'hole_trace.py'), '--seed', str(seed), '--ref', str(REF),
                            '--out', str(OUT)], stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(6) as ex:
        codes = list(ex.map(one, range(1001, 1007)))
    print('done', codes)
