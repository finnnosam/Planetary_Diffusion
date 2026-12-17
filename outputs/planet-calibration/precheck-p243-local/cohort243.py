"""Test whether a grid address shared with an old copy really incurred a duplicate debit."""
import numpy as np

from earth243 import OUT, ROOT, restart, run242, win
from control242 import records

folder = OUT/'cohort'
log = records(folder, [42])
s, hosts, short = restart(42, run242.BASE)
s.crossing_rule = 'incoming'
start = {(p.id, i): (p.id, i) for p in s.plates for i in np.flatnonzero(p.mask & ~p.cont & (p.born == -87))}
paid = set()


def move(src, old, dst, new):
    for j in np.flatnonzero(~src.cont[old] & (src.born[old] == -87)):
        key = dst.id, new[j]
        assert key not in start
        start[key] = start.pop((src.id, old[j]))


s._on_host_move = move
for age in range(41, -1, -1):
    hosts, _ = win.advance(s, hosts, short, age+1, ROOT)
    assert win.digest(s.state()) == log[age]['digest']
    with np.load(folder/f'loss-{age:03}.npz') as f:
        for j in np.flatnonzero(f['born'] == -87):
            key = f['down'][j], f['site'][j]
            source = start[key]
            assert source not in paid
            paid.add(source)
            if key == (59, 212823):
                print('shared address', age, source, f['area'][j]/1.e6, flush=True)
        for j in np.flatnonzero(f['removed_born'] == -87):
            start.pop((f['removed_down'][j], f['removed_site'][j]), None)
print('unique paid columns born at 87 Ma', len(paid))
