"""Audit effective ownership and pre-erosion loads on the actual retained-grid restarts."""
import json
import sys
from unittest.mock import patch
import numpy as np
from paired import DATA, ROOT, original_return, monitor, trace, equirect_nodes, reduce_grid
from scripts import earth_forced as driver


@original_return()
def check(start,mode,steps):
    folder = (DATA/f'{mode}-{start}').resolve()
    age = start-5
    s,hosts = driver.resume(ROOT/'warm',age,folder)
    rows = {int(-r['t']):r for r in map(json.loads,(folder/'history.jsonl').read_text().splitlines())}
    g = s.g
    near = g.xyz@g.xyz[56089]>np.cos(450e3/g.radius)
    idx = equirect_nodes(g,720)
    observed = trace(s,near)
    transfer = driver.transfer
    for t in range(age-1,age-steps-1,-1):
        details = []
        def audit(sim,old,labels,vectors):
            mapped,stats = transfer(sim,old,labels,vectors)
            total = residual = best = 0.
            for pl in sim.plates:
                ids = np.flatnonzero(pl.mask&(pl.under==0))
                a = g.area[ids]
                total += a.sum()
                if pl.id not in sim.remnants or not ids.size:
                    continue
                w = sim._forward_nodes(pl)[ids]
                key = sim.remnants[pl.id]
                keys,inv = np.unique(labels[w],return_inverse=True)
                shares = np.bincount(inv,weights=a)
                missed = a[labels[w]!=key].sum()
                residual += missed
                best += a.sum()-max(shares)
                details.append([pl.id,key,int(keys[shares.argmax()]),round(a.sum()/1e6),round(missed/1e6)])
            print(t,'actual, residual, avoidable pp',np.round([stats['mismatch_pct'],100*residual/total,
                                                             100*(residual-best)/total],3),details,flush=True)
            return mapped,stats
        with patch.object(driver,'transfer',audit):
            hosts,stats = driver.drive(s,hosts,ROOT/'stages',t+1)
        st = s.state()
        for k,v in dict(**stats,**monitor(s,st),**observed,prior_m=float(s.z_last.max())).items():
            assert rows[t][k]==v,(t,k,v,rows[t][k])
        path = folder/f'{t}.npz'
        if path.exists():
            with np.load(path) as data:
                for k,v in [('z',st['elevation_m']),('before',s.z_last),('sed',st['sediment_m'])]:
                    np.testing.assert_array_equal(data[k],reduce_grid(v[idx],4))


if __name__=='__main__':
    check(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
