"""Replay the two historical starts on the same 40 prescribed stages."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import numpy as np
from columns import Columns, AGES
from scripts.earth_replay import rotations, prescribe, restored
from scripts.earth_forced import drive
from scripts.plate_origins import monitor
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
sys.path.append(str(Path(__file__).resolve().parents[1]/'precheck-p181-coasts'))
from score import files, metrics
from masks import HISTORY, OUT as COASTS

RIDGE = Path('outputs/earth-ridge-182')
OUT = Path('outputs/earth-relief-183')
NAMES = ('original','attached')


def controls(name):
    if name=='attached':
        return RIDGE/'verified',RIDGE/'attached',RIDGE/'verified/prescribed.npy','run.jsonl'
    root,prefix = files('original-slabs','prescribed')
    return root,COASTS/'extension/original-slabs',prefix.with_suffix('.npy'),'log.jsonl'


def check(s):
    assert s.p['water_volume_km3']==1.335e9
    volume = np.maximum(-s._surface[1],0.)@s.g.area/1e9
    np.testing.assert_allclose(volume,1.335e9,rtol=1.e-6)
    rec = s.mantle.flow.record
    np.testing.assert_allclose(rec.total_mass()+rec.exited_kg,rec.deposited_kg,rtol=1.e-10)
    return volume


def run(name):
    folder = OUT/name
    folder.mkdir()
    root,previous,early,log = controls(name)
    ref = [json.loads(r) for r in (previous/log).read_text().splitlines()]
    maps = np.load(early)
    s,meta = restored(root,None,True)
    ids = meta['initial_ids']
    hosts = dict(zip(ids,s.plates,strict=True))
    first = rotations(ids)
    idx = equirect_nodes(s.g,720)
    observer = Columns(s)
    with (folder/'history.jsonl').open('x') as f:
        for i in range(41):
            age = 250-i
            if 0<i<=10:
                q = prescribe(s,first[i-1])
                s.step()
                np.testing.assert_allclose([p.Q for p in s.plates],q,rtol=0,atol=1.e-8)
            elif i>10:
                hosts,_ = drive(s,hosts,HISTORY/'stages',age+1)
            observer.prune()
            st = s.state()
            row = dict(**monitor(s,st),sea=s.sea_level,water=check(s))
            assert row['minimum']>0 and all(ref[i][k]==v for k,v in row.items())
            print(json.dumps(row,allow_nan=False),file=f,flush=True)
            if i<=10 or age in AGES:
                expected = maps[i] if i<=10 else np.load(previous/f'{age}.npy')
                np.testing.assert_array_equal(reduce_grid(st['elevation_m'][idx],4),expected)
            if age in AGES:
                observer.save(folder)
                print(name,age,'matched Mkm²',s.g.area[observer.fields['matched']].sum()/1e12,flush=True)


if __name__=='__main__':
    OUT.mkdir()
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run,NAMES))
