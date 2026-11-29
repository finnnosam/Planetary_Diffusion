r"""Pass 125: the eight merge_trace.py replays at once, two threads each (development seeds 1001-1006 on today's default;
seed 1033's control and thickening_local_isostasy arm from pass 124's pre-check). Run from the repo root:
  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p125-merge\run_all.py"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/'runs'
CAL = Path('outputs/planet-calibration')
DEV = CAL/'sweep-20261128-125543'/'therm_read-nearest'
PC = CAL/'sweep-20261129-094937'
JOBS = [(s, DEV, [], '') for s in range(1001, 1007)] + [
    (1033, PC/'thickening_local_isostasy-False', [], '_control'),
    (1033, PC/'thickening_local_isostasy-True', ['thickening_local_isostasy=True'], '_arm')]


def one(job):
    seed, ref, params, tag = job
    OUT.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, NUMBA_NUM_THREADS='2')
    cmd = [sys.executable, '-B', str(HERE/'merge_trace.py'), '--seed', str(seed), '--ref', str(ref), '--out', str(OUT),
           '--tag', tag] + sum((['--param', p] for p in params), [])
    with (OUT/f'log_{seed}{tag}.txt').open('w') as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
    print(seed, tag, 'exit', r.returncode, flush=True)
    return r.returncode


if __name__ == '__main__':
    with ThreadPoolExecutor(len(JOBS)) as ex:
        codes = list(ex.map(one, JOBS))
    print('done', codes)
