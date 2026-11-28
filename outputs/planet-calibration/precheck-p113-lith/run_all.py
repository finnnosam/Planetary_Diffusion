"""Pass 113: the twelve lith_budget.py replays (seeds 1001-1006 x arms A, C), eight at a time. Run from the repo root:

  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p113-lith\\run_all.py
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'


def one(job):
    arm, seed = job
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{arm}_{seed}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'lith_budget.py'), '--seed', str(seed), '--arm', arm,
                            '--out', str(OUT)], stdout=f, stderr=subprocess.STDOUT, env=env)
    print(arm, seed, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    jobs = [(arm, s) for s in range(1001, 1007) for arm in ('C', 'A')]
    with ThreadPoolExecutor(8) as ex:
        codes = list(ex.map(one, jobs))
    print('done', codes)
