"""Recover present loads from the adopted history without approximating slab supply."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_grid.paths import OUTPUTS

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p231-handover'))
from verify231 import ADOPTED, ROOT, initializer, forced, win
from run230 import diagnostics
from scripts.earth_event_atlas import save

OUT = OUTPUTS/'earth-gravity-232'


def replay():
    OUT.mkdir(exist_ok=True)
    base = ADOPTED/'lagged'
    h = {r['age']:r for r in map(json.loads,(base/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver',initializer):
        sim,hosts = forced.resume(ROOT,42,base)
    assert sim.retain_continents and sim.conserve_refills
    rows = []
    crossings = []
    f = sim.mantle.flow
    record = f.record
    assert record.v_lm==.012
    for t in range(42,-1,-1):
        if t != 42:
            # Capture the incoming velocity before lower-mantle parcels merge.
            z = record.z
            dt = np.where(z==0.,-t-record.born,1.)
            speed = record.speed*record.sd*1000
            hit = (z<660e3)&(speed>0)&(z/1000+dt*speed>=660)
            when = t+dt[hit]-(660-z[hit]/1000)/speed[hit]
            crossings.append(np.column_stack([when,record.mass[hit],speed[hit]]))
            hosts,_ = forced.drive(sim,hosts,ROOT/'stages',t+1)
        win.water(sim)
        assert win.digest(sim.state()) == h[t]['digest'],t
        row = diagnostics(sim)
        np.testing.assert_allclose(row['rms'],h[t]['rms'])
        rows.append(dict(age=t,**row))
        if t%10==0 or t==42:
            print(t,row['rms'],flush=True)
    flow = np.vstack(crossings)
    depths = record.z/1000.
    np.savez_compressed(OUT/'crossings.npz',flow=flow,
                        above=record.mass[(depths>=500)&(depths<650)].sum(),
                        below=record.mass[(depths>=700)&(depths<850)].sum())
    loads = f.record.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
    np.testing.assert_allclose(f.kernels.surface(loads)[0]/f.rho_m,f.H,atol=1.e-7)
    np.savez_compressed(OUT/'adopted.npz',loads=loads,radii=f.radii)
    save(OUT/'replay.csv',rows)


if __name__ == '__main__':
    replay()
