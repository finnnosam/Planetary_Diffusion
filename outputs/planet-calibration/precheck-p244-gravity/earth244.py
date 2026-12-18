"""Paired full prescribed Earth histories with identical removal observations."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

PROBES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROBES/'precheck-p242-continuity'))
import run242
sys.path.insert(0, str(PROBES/'precheck-p233-transport'))
from control242 import ROOT, OUT as PREV, FULL, BASE, forced, win, prior, records, restore, mf
from compare237 import save
from compare240 import balance, present, CubeSphere, regions
from budget232 import fields, kernels, metrics, prod, rms, geoids, L, R, compare_depth

OUT = PREV.parent/'earth-gravity-244'
PATHS = dict(control=FULL, geometry=PREV/'history', continuity=PREV/'continuous',
             local=OUT/'local', junction=OUT/'junction', profile=OUT/'profile')


def initial(name):
    s, hosts, short = restore(250, FULL)
    if name == 'local':
        s.p['claim_rule'] = 'local'
    assert win.digest(s.state()) == next(r['digest'] for r in
        map(json.loads, (BASE/'history.jsonl').read_text().splitlines()) if r['age'] == 250)
    return s, hosts, short


def run(name):
    assert name in ('local', 'junction', 'profile')
    if (OUT/name/'replay-250.jsonl').exists():
        raise FileExistsError(name)
    with patch.multiple(run242, OUT=OUT, restore=lambda *_: initial(name)):
        if name == 'profile':
            with patch.object(mf.SlabRecord, 'advance', profile_step()):
                run242.run(250, 0, 'continuity', name)
        else:
            run242.run(250, 0, 'raster' if name == 'local' else name, name)


def profile_step():
    from run233 import step
    def advance(record, dt_myr, radius, *, arrival=None):
        step(record, dt_myr, radius, arrival, True, None)
    return advance


if __name__ == '__main__':
    run(sys.argv[1])
