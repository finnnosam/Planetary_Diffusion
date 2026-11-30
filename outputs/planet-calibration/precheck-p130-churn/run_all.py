r"""Pass 130: the 24 churn_trace.py runs (seeds 1001-1006 x arms F0-F3), eight at a time, two threads each. Run from
the repo root:  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p130-churn\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'
JOBS = [(s, a) for s in range(1001, 1007) for a in ('F0', 'F1', 'F2', 'F3')]


def one(job):
    seed, arm = job
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    with (OUT/f'log_{seed}_{arm}.txt').open('w') as f:
        r = subprocess.run([sys.executable, '-B', str(HERE/'churn_trace.py'), '--seed', str(seed), '--arm', arm,
                            '--out', str(OUT)], stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, arm, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(8) as ex:
        codes = list(ex.map(one, JOBS))
    print('done', codes)
