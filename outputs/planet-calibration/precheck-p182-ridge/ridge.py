"""Cross fixed Earth Start additions and removals. Verify all prior runs during collection."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import shutil
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_replay import restored, prescribe, rotations
from scripts.earth_forced import drive
from scripts.earth_history import read_earth
from scripts.earth_relief import infer, save
from scripts.historical_start import historical
from scripts.plate_origins import monitor
from delivery import Delivery

sys.path.append(str(Path(__file__).resolve().parents[1]/'precheck-p181-coasts'))
from masks import OUT as LAST, START, HISTORY, SLABS
from score import files, metrics

OUT = Path('outputs/earth-ridge-182')
OLD = ('forward','only505','omit505')
CROSS = {'both-small':('forward','only505'), 'one-large':('only505','forward')}


def build(folder, data, ages, info):
    np.savez_compressed(folder/'initial.npz',**dict(data,ages=ages))
    slabs = shutil.copyfile(SLABS,folder/'slabs.npz')
    s,meta = historical(folder/'initial.npz',0,slabs=slabs)
    thick,fit = infer(s,read_earth(250),spatial=True)
    save(folder,thick,fit)
    (folder/'initial.json').write_text(json.dumps(dict(**meta,changes={},relief=fit,coast_fit=info),indent=2))


def cross(name,folder,data):
    add,remove = CROSS[name]
    ages = data['ages'].copy()
    c = np.isnan(ages)
    with np.load(LAST/add/'initial.npz') as f:
        ages[~c & np.isnan(f['ages'])] = np.nan
    with np.load(LAST/remove/'initial.npz') as f:
        ages[c] = f['ages'][c]
    build(folder,data,ages,dict(add=add,remove=remove))


def run(name):
    folder = OUT/name
    folder.mkdir()
    data = dict(np.load(START/'control/initial.npz'))
    if name in CROSS:
        cross(name,folder,data)
    replay(name,folder,data)


def replay(name,folder,data,observer=Delivery):
    root = folder
    if name in OLD:
        old = LAST/'extension'/(name+'-slabs')
        root,prefix = files(name+'-slabs','prescribed')
        logs = [json.loads(line) for line in (old/'log.jsonl').read_text().splitlines()]
    s,meta = restored(root,None,True)
    g = s.g
    hosts = dict(zip(meta['initial_ids'],s.plates,strict=True))
    first = rotations(meta['initial_ids'])
    index = equirect_nodes(g,720)
    probe = observer(s,meta['initial_ids'],np.isfinite(data['ages']),folder)
    with (folder/'run.jsonl').open('x') as log:
        for i in range(41):
            age = probe.age = 250-i
            if 0 < i <= 10:
                q = prescribe(s,first[i-1])
                s.step()
                np.testing.assert_allclose([p.Q for p in s.plates],q,atol=1e-8,rtol=0)
            elif i > 10:
                hosts,_ = drive(s,hosts,HISTORY/'stages',age+1)
            probe.retain()
            st = s.state()
            z = st['elevation_m']
            volume = np.maximum(-s._surface[1],0)@g.area/1e9
            np.testing.assert_allclose(volume,1.335e9,rtol=1e-6)
            record = s.mantle.flow.record
            np.testing.assert_allclose(record.total_mass()+record.exited_kg,record.deposited_kg,rtol=1e-10)
            row = dict(**monitor(s,st),water=volume,sea=s.sea_level)
            assert row['minimum'] > 0
            if name in OLD:
                assert all(logs[i][k]==v for k,v in row.items())
            row.update(node=int(z.argmax()),above_km2=g.area[z>8850].sum()/1e6)
            print(json.dumps(row,allow_nan=False),file=log,flush=True)
            if i<=10 or age in (230,220,210):
                m = reduce_grid(z[index],4)
                if name in OLD:
                    if name == 'forward' and i<=10:
                        np.testing.assert_array_equal(m,np.load(prefix.with_suffix('.npy'))[i])
                    elif (old/f'{age}.npy').exists():
                        np.testing.assert_array_equal(m,np.load(old/f'{age}.npy'))
                if i in (0,5,10,20,30,40):
                    np.save(folder/f'{age}.npy',m)
            if age in (223,222,221):
                np.savez_compressed(folder/f'z{age}.npz',z=z)
            if not i%10 or age==221:
                print(name,age,round(row['peak']),flush=True)


if __name__ == '__main__':
    OUT.mkdir()
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(run,[*OLD,*CROSS]))
