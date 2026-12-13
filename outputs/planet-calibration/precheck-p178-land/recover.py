"""Restore the exact full surface inputs of the pass 176 baseline in three verified segments."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p174-drowning'))
from earth_trace import ROOT, surface, resume, restored
from scripts.earth_forced import resume as checkpoint, drive
from scripts.plate_origins import monitor, FIELDS

REF = Path('outputs/earth-retirement-176/weld-85').resolve()
OUT = Path('outputs/earth-land-178')
AGES = tuple(range(80, -1, -10))


def run(bounds):
    start, end = bounds
    s, hosts = resume(start) if start == 85 else checkpoint(ROOT, start, REF)
    rows = {int(-r['t']): r for r in map(json.loads, (REF/'history.jsonl').read_text().splitlines())}
    for t in range(start, end-1, -1):
        stats = {}
        if t < start:
            hosts, stats = drive(s, hosts, ROOT/'stages', t+1)
        st = s.state()
        if t in rows:
            for k, v in dict(**monitor(s, st), **stats, sea=float(st['sea_level_m']),
                             prior_m=float(s.z_last.max())).items():
                assert v == rows[t][k], (t, k, v, rows[t][k])
        if t in AGES:
            with np.load(REF/f'{t}.npz') as saved:
                for k in FIELDS:
                    np.testing.assert_array_equal(saved[k], st[k], err_msg=f'{t} Ma {k}')
            if t > end or end == 0:
                surface(s, t, OUT)
                print('Verified surface', t, flush=True)
        elif t % 5 == 0:
            print('Replay', start, t, flush=True)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=False)
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(run, [(85, 50), (50, 20), (20, 0)]))
