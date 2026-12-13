"""Repeat the interrupted history, checking flow conservation, the exact prefix and its restart."""
import inspect
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics.sim import PlateSim
from scripts import earth_forced as d


def check_prefix(root, folder):
    old, new = root/'forced', root/folder
    first = (old/'history.jsonl').read_text().splitlines()
    second = (new/'history.jsonl').read_text().splitlines()
    assert len(first) == 245 and len(second) == 251
    for a, b in zip(first, second):
        assert json.loads(a) == json.loads(b)
    for path in sorted(old.glob('[0-9][0-9][0-9].npz')):
        with np.load(path) as a, np.load(new/path.name) as b:
            assert sorted(a.files) == sorted(b.files)
            for key in a.files:
                np.testing.assert_array_equal(a[key], b[key])
    print('Identical through 6 Ma including all saved maps')
    d.verify(root, folder, 10, 0)


def rerun(root, folder):
    solve = PlateSim._funded_flow
    spread = PlateSim._spread_crust

    def observe(sim, start, dt):
        th = spread(sim, start, dt)
        if sim.t == -5:
            print('5 Ma flow at 74632', start[74632], th[74632])
        return th

    def verify(sim, before, rift, dt):
        th, unpaid = solve(sim, before, rift, dt)
        if np.any(unpaid != rift):
            ids = np.flatnonzero(unpaid != rift)
            assert np.all(th+unpaid >= 0)
            net = th-before+unpaid-rift
            area = sim.g.area
            moved = (np.abs(net)*area).sum()*.5
            relative = abs((net*area).sum())/moved
            print('retry', sim.t, ids, th[ids]+unpaid[ids], moved/1e9, relative)
            assert relative < 1.e-9
        return th, unpaid

    opts = {'complete_host_search': False} if 'complete_host_search' in inspect.signature(d.run).parameters else {}
    with patch.object(PlateSim, '_spread_crust', observe), patch.object(PlateSim, '_funded_flow', verify):
        d.run(root, folder, checkpoints=[240, 180, 130, 85, 51, 40, 20, 10, 1], **opts)


if __name__ == '__main__':
    root, folder = Path(sys.argv[1]), sys.argv[2]
    if not (root/folder).exists():
        rerun(root, folder)
    check_prefix(root, folder)
