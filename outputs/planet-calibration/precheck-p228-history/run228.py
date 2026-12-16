"""Paired prescribed Earth histories from the original physical start, with reverse material links."""
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import numpy as np
from planet_grid.paths import OUTPUTS

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p217-welds'))
from replay import ROOT, Record, forced, win, slab_supply
from links import decode
from collect import diff

OUT = OUTPUTS/'earth-history-228'
ARMS = ('lagged','continuous')


def run(arm, *, destination=OUT, configure=None, diagnostics=None):
    assert arm in ARMS
    out = destination/arm
    sim,hosts,short = win.start(ROOT)
    sim.network_rule = forced.DEFAULT_NETWORK_RULE
    sim.advect_domains = True
    sim.parent_frame = 'retain'
    sim.crossing_rule = 'material'
    assert sim.network_rule=='persist' and sim.p['flow_power']=='physical'
    assert sim.p['mantle_water_rule']=='lagged' and sim.g.n==217
    sim.p['mantle_water_rule'] = arm
    if configure is not None:
        configure(sim)
    sim.__class__ = Record
    original = slab_supply.collect

    def removal(s,pl,wn,hidden,gone):
        removed.append(np.flatnonzero(gone)+pl.id*s.g.size)
        return original(s,pl,wn,hidden,gone)

    out.mkdir(parents=True,exist_ok=False)
    (out/'params.json').write_text(json.dumps(sim.p,sort_keys=True,indent=1))
    start = time.monotonic()
    with (out/'history.jsonl').open('x') as log, patch.object(slab_supply,'collect',removal):
        for age in range(250,-1,-1):
            extra,info = {},{}
            if age<250:
                sim.blocks,sim.weld,sim.moves,removed = [],[],[],[]
                hosts,info = win.advance(sim,hosts,short,age+1,ROOT)
                blocks = [decode(sim.g,b) for b in sim.blocks]
                extra.update({f'{i}_{k}':v for i,b in enumerate(blocks) for k,v in vars(b).items()})
                extra.update(moves=np.concatenate(sim.moves+[np.empty((2,0),'i4')],axis=1).astype('i4'),
                             entered=diff(sim.entered), reader=diff(sim.reader),
                             removed=np.concatenate(removed+[np.empty(0,'i4')]).astype('i4'),count=len(blocks))
            st = sim.state()
            water = win.water(sim)
            row = dict(age=age, water=water, sea=float(sim.sea_level), **forced.monitor(sim,st),
                       digest=win.digest(st), **info)
            if age<250:
                row.update(forced.erosion_peak(sim,st))
            if diagnostics is not None:
                row.update(diagnostics(sim))
            plates = sorted(sim.plates,key=lambda p:p.id)
            if age%5==0:
                extra.update(cont=np.packbits(st['continental']))
            np.savez_compressed(out/f'{age:03}.npz',live=diff(win.keys(sim)),
                                ids=[p.id for p in plates],Q=[p.Q for p in plates],
                                z=sim._surface[1].astype('f4'), sea=sim.sea_level, **extra)
            print(json.dumps(row,allow_nan=False),file=log,flush=True)
            if age in (85,42):
                # Save only the driver, excluding observer scratch fields.
                for k in ('moves','weld','blocks','entered','before','reader','pending'):
                    vars(sim).pop(k,None)
                sim.__class__ = win.Driven
                forced.save_checkpoint(ROOT,out,sim,hosts)
                sim.__class__ = Record
            if age%10==0 or age==249:
                print(arm,age,round(time.monotonic()-start,1),row['peak'],flush=True)


if __name__=='__main__':
    run(sys.argv[1])
