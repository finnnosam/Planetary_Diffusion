"""Replay late stages exactly, keeping only the final load harmonics and a small time series."""
import json
import sys
from unittest.mock import patch
import numpy as np

from run230 import OUT, configure, diagnostics
from sites229 import HISTORY
from verify228 import ROOT, forced, win
from scripts.earth_event_atlas import save


def restore(rule,age):
    if rule not in ('open','partial'):
        raise ValueError(rule)
    base = HISTORY if rule=='open' else OUT
    original = forced._restore_driver
    def init(root):
        sim,meta = original(root)
        if rule=='partial':
            configure(sim)
        return sim,meta
    with patch.object(forced,'_restore_driver',init):
        sim,hosts = forced.resume(ROOT,age,base/'lagged')
    assert sim.p['mantle_interface']==rule
    return sim,hosts


def run(rule,age=42,stop=0):
    base = HISTORY if rule=='open' else OUT
    sim,hosts = restore(rule,age)
    rows = []
    for t in range(age,stop-1,-1):
        if t!=age:
            hosts,_ = forced.drive(sim,hosts,ROOT/'stages',t+1)
        win.water(sim)
        with (base/'lagged/history.jsonl').open() as fp:
            expected = next((r for r in map(json.loads,fp) if r['age']==t),None)
        if expected:
            assert win.digest(sim.state())==expected['digest'],(rule,t)
        rows.append(dict(age=t,digest=win.digest(sim.state()),**diagnostics(sim)))
        if t%10==0 or t==age:
            print(rule,t,rows[-1]['rms'],flush=True)
    if stop==0:
        f = sim.mantle.flow
        loads = f.record.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
        np.testing.assert_allclose(f.kernels.surface(loads)[0]/f.rho_m,f.H,atol=1e-7)
        np.savez_compressed(OUT/f'{rule}-loads.npz',loads=loads)
        save(OUT/f'{rule}-late.csv',rows)


if __name__=='__main__':
    run(sys.argv[1],*map(int,sys.argv[2:]))
