"""Read the columns and collision increments around the two high 221 Ma peaks."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_replay import restored, prescribe, rotations
from scripts.earth_forced import drive
from scripts.plate_origins import monitor
from masks import OUT, HISTORY, START
from score import files


def run(name):
    folder = OUT/'extension'/name
    logs = [json.loads(line) for line in (folder/'log.jsonl').read_text().splitlines()]
    root, prefix = files(name,'prescribed')
    expected = np.load(prefix.with_suffix('.npy'))
    s,meta = restored(root,None,True)
    g = s.g
    with np.load(START/'control/initial.npz') as f:
        old = f['ages']
    hosts = dict(zip(meta['initial_ids'],s.plates,strict=True))
    first = rotations(meta['initial_ids'])
    index = equirect_nodes(g,720)
    retained = {p.id:p.mask & p.cont for p in s.plates}
    incoming = np.zeros(g.size)
    spread = s._spread_collision

    def observe(v):
        delivered = spread(v)
        incoming[:] = delivered/g.area
        return delivered

    s._spread_collision = observe
    for i in range(41):
        age = 250-i
        incoming.fill(0)
        if 0 < i <= 10:
            q = prescribe(s,first[i-1])
            s.step()
            np.testing.assert_allclose([p.Q for p in s.plates],q,rtol=0,atol=1e-8)
        elif i > 10:
            hosts,_ = drive(s,hosts,HISTORY/'stages',age+1)
        st = s.state()
        assert all(logs[i][k] == v for k,v in monitor(s,st).items())
        assert s.sea_level == logs[i]['sea']
        np.testing.assert_allclose(np.maximum(-s._surface[1],0)@g.area/1e9,1.335e9,rtol=1e-6)
        if i <= 10 or age in (230,220,210):
            m = reduce_grid(st['elevation_m'][index],4)
            np.testing.assert_array_equal(m,expected[i] if i <= 10 else np.load(folder/f'{age}.npy'))
        for p in s.plates:
            if p.id in retained:
                retained[p.id] &= p.mask & p.cont
        if i < 12:
            continue
        z = st['elevation_m']
        loc = np.flatnonzero((incoming>0) | (z>4000))
        src = s._claim_idx[s.owner_slot[loc],loc]
        continuous = np.zeros(len(loc),bool)
        for pid,mask in retained.items():
            pick = s.owner[loc] == pid
            continuous[pick] = mask[src[pick]]
        np.savez_compressed(folder/f'peak{age}.npz',loc=loc,src=src,keep=continuous,
                            pid=s.owner[loc],z=z[loc],thick=s.world['thick'][loc],
                            incoming=incoming[loc],pre=s.z_last[loc],old=old[src])
        if logs[i]['peak'] > 8850:
            j = z[loc].argmax()
            print(name,age,loc[j],src[j],continuous[j],old[src[j]],s.owner[loc[j]],flush=True)


if __name__ == '__main__':
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(run,['original-slabs','full-slabs','forward-slabs']))
