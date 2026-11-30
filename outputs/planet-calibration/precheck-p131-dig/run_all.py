r"""Pass 131: the six dig_trace.py runs (seeds 1001-1006) at once, two threads each. Run from
the repo root:  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p131-dig\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'
JOBS = list(range(1001, 1007))


def one(job):
    seed = job
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{seed}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'dig_trace.py'), '--seed', str(seed),
                            '--out', str(OUT)], stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(6) as ex:
        codes = list(ex.map(one, JOBS))
    print('done', codes)
