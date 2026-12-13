"""Twenty-step full-resolution Earth forks around two archived plate retirements."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

OUT = Path(__file__).parent
sys.path.insert(0,str(OUT.parent/'precheck-p175-interior'))
from pathway import REF, ROOT, drive, resume, verify, original_return, monitor
from scripts.earth_history import equirect_nodes, reduce_grid
from scripts.earth_forced import save_checkpoint

DATA = ROOT.parent/'earth-retirement-176'
STARTS = (130,51)
MODES = ('weld','separate')


def trace(s,region):
    metrics = {}
    erode = s._erode
    def instrument(h):
        cut,deposit = erode(h)
        metrics.update(cut_m=float(-cut.min()), local_cut_m=float(-cut[region].min()),
                       removal_km3=float(-np.sum(cut*s.g.area)/1e9),
                       deposit_km3=float(np.sum(np.maximum(deposit,0)*s.g.area)/1e9))
        return cut,deposit
    s._erode = instrument
    return metrics


@original_return()
def run(task):
    start,mode = task
    folder = DATA/f'{mode}-{start}'
    folder.mkdir(parents=True)
    old = [json.loads(line) for line in (REF/'history.jsonl').read_text().splitlines()]
    s,hosts = resume(start)
    verify(s,start,old)
    s.separate_grids = mode!='weld'
    s.follow_material = mode=='material'
    a = s.g.area
    near = s.g.xyz@s.g.xyz[56089]>np.cos(450e3/s.g.radius)
    idx = equirect_nodes(s.g,720)
    stats = trace(s,near)
    with (folder/'history.jsonl').open('x') as f:
        for t in range(start-1,start-21,-1):
            then = perf_counter()
            hosts,info = drive(s,hosts,ROOT/'stages',t+1)
            elapsed = perf_counter()-then
            if mode=='weld':
                st = verify(s,t,old)
            else:
                st = s.state()
            record = s.mantle.flow.record
            np.testing.assert_allclose(record.total_mass()+record.exited_kg,record.deposited_kg,rtol=1e-10)
            z = st['elevation_m']
            hidden = sum(a[p.mask & (p.under>0)].sum() for p in s.plates)
            row = dict(**monitor(s,st),**info,**stats,seconds=elapsed,
                       hidden_km2=hidden/1e6,prior_m=float(s.z_last.max()),local_m=float(z[near].max()),
                       local_prior_m=float(s.z_last[near].max()),before_node=int(s.z_last.argmax()))
            print(json.dumps(row,allow_nan=False),file=f,flush=True)
            print(mode,t,round(row['prior_m']),round(row['peak']),row['plates'],flush=True)
            if t%10==0 or t==start-1 or t==start-20:
                np.savez_compressed(folder/f'{t}.npz',z=reduce_grid(z[idx],4),
                                    before=reduce_grid(s.z_last[idx],4),sed=reduce_grid(st['sediment_m'][idx],4))
            if s.separate_grids and t==start-5:
                del s._erode
                save_checkpoint(ROOT/'warm',folder,s,hosts)
                stats = trace(s,near)


if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run,[(t,m) for t in STARTS for m in (sys.argv[1:] or MODES)]))
