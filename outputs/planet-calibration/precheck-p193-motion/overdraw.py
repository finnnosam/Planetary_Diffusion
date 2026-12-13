"""Reproduce the 6 Ma failure and inspect withdrawals, without editing the trajectory."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics import crust, crust_flow
from scripts import earth_forced as d


def trace(root, folder='forced', age=10, stop=5):
    sim, hosts = d.resume(root, age, folder)
    log = [json.loads(line) for line in (root/folder/'history.jsonl').read_text().splitlines()]
    rift, flow, funded = sim._rift, crust_flow.flow, crust.funded_transfer

    def before():
        nonlocal r
        r = rift()
        return r

    def after(s, th, dt):
        nonlocal start, end
        start = th.copy()
        end = flow(s, th, dt)
        return end

    def observe(thick, remaining, calculate, totals, name):
        change = calculate(thick)
        ids = np.flatnonzero((remaining < 0) | (change < -remaining))
        for j in ids:
            print(name, 'at', j, 'owner', sim.owner[j], 'area km²', sim.g.area[j]/1e6,
                  'start', start[j], 'rift', r[j], 'flow', end[j]-start[j],
                  'remaining', remaining[j], 'request', change[j],
                  'retry', calculate(np.where(change < -remaining, remaining, thick))[j])
        return funded(thick, remaining, calculate, totals, name)

    def simultaneous(before, rift_change, dt):
        return sim._spread_crust(before, dt), rift_change

    start = end = r = None
    with patch.object(sim, '_rift', before), patch.object(crust_flow, 'flow', after), \
            patch.object(sim, '_funded_flow', simultaneous), \
            patch.object(crust, 'funded_transfer', observe):
        for t in range(age, stop, -1):
            print('from', t, 'minimum material', min(p.thick[p.mask].min(initial=np.inf) for p in sim.plates))
            try:
                hosts, stats = d.drive(sim, hosts, root/'stages', t)
            except ValueError as exc:
                if t != 6 or 'trench demand' not in str(exc):
                    raise
                assert end[74632]+r[74632] < -10509.
                print('Reproduced the simultaneous overdraw', exc)
                return
            state = sim.state()
            row = dict(**d.monitor(sim, state), sea=float(state['sea_level_m']), **stats,
                       **d.erosion_peak(sim, state))
            for k, v in row.items():
                if 251-t < len(log):
                    assert log[251-t][k] == v, (t, k)
            print('arrival', t-1, 'minimum world', row['minimum'], 'logged', 251-t < len(log))
    raise AssertionError('Expected the legacy flow to fail at 5 Ma')


if __name__ == '__main__':
    trace(Path(sys.argv[1]), *sys.argv[2:])
