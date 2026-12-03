r"""Pass 135: the twelve replay.py runs (arms False / True, seeds 1001-1006), eight at a time, two threads each.
Run from the repo root:  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p135-p4\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'
JOBS = [(s, arm) for s in range(1001, 1007) for arm in ('False', 'True')]


def one(job):
    seed, arm = job
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{arm}_{seed}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'replay.py'), '--seed', str(seed), '--arm', arm,
                            '--out', str(OUT)], stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, arm, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(8) as ex:
        codes = list(ex.map(one, JOBS))
    print('done', codes)
