"""Check the new diagnostic on a second trajectory with the current repaired solver."""
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from time import perf_counter

from paired import DATA, ROOT, drive, equirect_nodes, reduce_grid, monitor, trace, save_checkpoint
from scripts.plate_origins import FIELDS, erosion_peak
import earth_trace


def run(mode):
    s,hosts = earth_trace.resume(85)
    expected = {int(-x['t']):x for x in map(json.loads,(earth_trace.OUT/'final.jsonl').read_text().splitlines())}
    s.separate_grids = s.follow_material = mode=='material'
    folder = DATA/f'{mode}-85'
    folder.mkdir()
    g = s.g
    near = g.xyz@g.xyz[56089]>np.cos(450e3/g.radius)
    idx = equirect_nodes(g,720)
    stats = trace(s,near)
    with (folder/'history.jsonl').open('x') as f:
        for t in range(84,-1,-1):
            then = perf_counter()
            hosts,info = drive(s,hosts,ROOT/'stages',t+1)
            elapsed = perf_counter()-then
            st = s.state()
            measures = monitor(s,st)
            if mode=='weld':
                for k,v in measures.items():
                    assert v==expected[t][k],(t,k)
            r = s.mantle.flow.record
            np.testing.assert_allclose(r.total_mass()+r.exited_kg,r.deposited_kg,rtol=1.e-10)
            hidden = sum(g.area[p.mask&(p.under>0)].sum() for p in s.plates)
            row = dict(**measures,**info,**stats,**erosion_peak(s,st),seconds=elapsed,hidden_km2=hidden/1e6,
                       prior_m=float(s.z_last.max()),before_node=int(s.z_last.argmax()),
                       local_m=float(st['elevation_m'][near].max()),local_prior_m=float(s.z_last[near].max()),
                       sea=float(st['sea_level_m']))
            print(json.dumps(row,allow_nan=False),file=f,flush=True)
            if t%10==0:
                print(mode,t,row['plates'],round(row['prior_m']),flush=True)
                np.savez_compressed(folder/f'{t}.npz',z=reduce_grid(st['elevation_m'][idx],4),
                                    before=reduce_grid(s.z_last[idx],4),sed=reduce_grid(st['sediment_m'][idx],4),
                                    **{k:st[k] for k in FIELDS})
            if t in (50,20):
                del s._erode
                save_checkpoint(ROOT,folder,s,hosts)
                stats = trace(s,near)


if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run,('weld','material')))
