"""Read the committed slab ledger at the call to deposit, without changing the solver."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p233-transport'))
from run233 import ADOPTED, ROOT, initializer, forced, win, OUTPUTS, save, diagnostics, mf, OUT as PRIOR
from planet_tectonics import slab_supply

OUT = OUTPUTS/'earth-burial-234'
BASE = ADOPTED/'lagged'
DEPOSIT = mf.SlabRecord.deposit


def watch(record,xyz,dirn,mass,speed_m_yr,t):
    caller = sys._getframe(1)
    assert caller.f_code is slab_supply.finish.__code__
    v = caller.f_locals
    sim = v['sim']
    i = v['accepted']
    keep = mass>0
    data = {k:v[k][i][keep] for k in ('down','site','born','node','over','cell','speed','entry','source','area')}
    for k in ('front_down','front_over','front_time'):
        data[k] = v[k][i][keep]
    data.update(pos=xyz[keep],direction=dirn[keep],mass=mass[keep])
    np.testing.assert_array_equal(data['speed'],speed_m_yr[keep])
    np.testing.assert_array_equal(data['entry'],t[keep])
    gone = v['gone']
    data.update(removed_down=v['down'][gone],removed_over=v['over'][gone],
                removed_node=v['node'][gone],removed_site=v['site'][gone],
                removed_born=v['born'][gone],removed_match=i[gone])
    np.savez_compressed(OUT/f'loss-{-int(sim.t):03}.npz',**data)
    return DEPOSIT(record,xyz,dirn,mass,speed_m_yr,t)


def run(start,end,*,trial=False,checkpoint=None):
    OUT.mkdir(parents=True,exist_ok=True)
    expected = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver',initializer):
        if start==250:
            sim,hosts,short = win.start(ROOT)
            sim.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(sim)
        else:
            sim,hosts = forced.resume(ROOT,start,checkpoint or (BASE if start in (85,42) else OUT))
            short = None
    assert sim.conserve_refills and sim.crossing_rule=='material' and sim.retain_continents
    with patch.object(mf.SlabRecord,'deposit',watch), (OUT/f'replay-{start}.jsonl').open('w') as log:
        for age in range(start,end-1,-1):
            if age<start:
                hosts,stats = win.advance(sim,hosts,short,age+1,ROOT)
            digest = win.digest(sim.state())
            if not trial or age==start:
                assert digest==expected[age]['digest'],age
            d = diagnostics(sim)
            if not trial or age==start:
                np.testing.assert_allclose(d['supplied'],expected[age]['supplied'],rtol=1e-12)
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(sim,'remnants',{}))
            info = dict(age=age,digest=digest,water=win.water(sim),ids=ids,**d)
            if trial:
                assert ids[7]==926 and ids[13]==301
                info.update(sea=float(sim.sea_level),peak=float(sim._surface[1].max()))
                np.savez_compressed(OUT/f'surface-{age}.npz',raw=sim._surface[1],H=sim.mantle.flow.H)
            if age<start:
                info.update(supply=sim.slab_supply)
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            if not trial and age in (120,100,90) and age<start:
                forced.save_checkpoint(ROOT,OUT,sim,hosts)
            if age%5==0 or age==start-1:
                print(age,d['supplied'],flush=True)


if __name__=='__main__':
    run(*map(int,sys.argv[1:]))
