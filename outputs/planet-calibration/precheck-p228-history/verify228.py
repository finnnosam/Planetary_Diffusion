"""Verify full-driver checkpoint identity and the first step after restoring it."""
from unittest.mock import patch
import json
import sys
import numpy as np

from run228 import ROOT, OUT, ARMS, win, forced
from maps228 import history


def resume(arm,age):
    """The physical initializer is shared. Restore the one permitted arm override before reading."""
    assert arm in ARMS and age in (85,42)
    restore = forced._restore_driver

    def init(root):
        sim,meta = restore(root)
        sim.p['mantle_water_rule'] = arm
        return sim,meta

    with patch.object(forced,'_restore_driver',init):
        return forced.resume(ROOT,age,OUT/arm)


def start():
    sim,_,_ = win.start(ROOT)
    initial = []
    for arm in ARMS:
        sim.p['mantle_water_rule'] = arm
        state = sim.state()
        assert win.digest(state)==history(arm)[0]['digest']
        initial.append(state)
    for k in initial[0]:
        if k!='dynamic_topography_m':
            np.testing.assert_array_equal(initial[0][k],initial[1][k])
    print('Shared start. Recovered displacement diagnostic differs by at most',
          abs(initial[0]['dynamic_topography_m']-initial[1]['dynamic_topography_m']).max())


def check(arm,age):
    sim,hosts = resume(arm,age)
    saved = {r['age']:r['digest'] for r in history(arm)}
    for t in (age,age-1):
        if t!=age:
            hosts,_ = forced.drive(sim,hosts,ROOT/'stages',age)
        win.water(sim)
        assert win.digest(sim.state())==saved[t],(arm,t)
        with np.load(OUT/arm/f'{t:03}.npz') as f:
            np.testing.assert_array_equal(f['live'].cumsum(),win.keys(sim))
    print(arm,age,'restored and verified',flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:] or ['start','85','42']:
        if arg=='start':
            start()
        else:
            for arm in ARMS:
                check(arm,int(arg))
