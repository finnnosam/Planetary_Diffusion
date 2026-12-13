"""Delayed and separate-grid branches at one particular retiring ID."""
from concurrent.futures import ProcessPoolExecutor
import json
from unittest.mock import patch
import numpy as np

from pathway import OUT, ROOT, REF, resume, original_return, verify
from scripts import earth_forced as driver
from spike import CENTER


@original_return()
def study(case):
    s,hosts = resume(51)
    rows = [json.loads(line) for line in (REF/'history.jsonl').read_text().splitlines()]
    verify(s,51,rows)
    g = s.g
    near = g.xyz@g.xyz[CENTER] > np.cos(450e3/g.radius)
    old = hosts[529]
    assert old.id==89
    merge,change,transfer = s.merge,driver.change_host,driver.transfer
    result = {}
    for t in range(50,45,-1):
        separate = case in ('keep','direct') or (case=='delay' and t==50)
        def weld(big,small):
            if small is not old or not separate:
                return merge(big,small)
        def move(grid,src,*args):
            if src is old and separate and case!='direct':
                return 0.
            return change(grid,src,*args)
        def join(sim,current,labels,vectors):
            assert 529 not in vectors
            mapped,stats = transfer(sim,current,labels,vectors)
            if separate and old in sim.plates:
                mapped[529] = old
                vectors[529] = vectors[301]
            # Recompute mismatch using the successor as the effective ID.
            assigned = {p.id:(301 if k==529 else k) for k,p in mapped.items()}
            total = missed = 0.
            for p in sim.plates:
                live = np.flatnonzero(p.mask & (p.under==0))
                w = sim._forward_nodes(p)[live]
                total += g.area[live].sum()
                missed += g.area[live[labels[w]!=assigned[p.id]]].sum()
            result[t] = dict(mismatch=100*missed/total, crust=stats['crust_delta_km3'],
                             cover=stats['sediment_delta_km3'],retired=stats['retired'])
            return mapped,stats
        trace = {}
        def instrument(fn):
            def measure(thick):
                cut,dep = fn(thick)
                trace.update(cut=-cut[near].min(),dep=dep[near].max())
                return cut,dep
            return measure
        with (patch.object(s,'merge',weld),patch.object(driver,'change_host',move),
              patch.object(driver,'transfer',join),patch.object(s,'_erode',instrument(s._erode))):
            hosts,_ = driver.drive(s,hosts,ROOT/'stages',t+1)
        if case=='original':
            verify(s,t,rows)
        h = s._surface[1]
        result[t].update(**trace,before=s.z_last[near].max(),local=h[near].max(),global_peak=h.max(),
                         site=h[CENTER],alive=old in s.plates)
        print(case,t,*(round(result[t][k],2) for k in ('before','cut','local','global_peak','mismatch')),flush=True)
    (OUT/f'isolate-{case}.json').write_text(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(study,('original','delay','keep','direct')))
