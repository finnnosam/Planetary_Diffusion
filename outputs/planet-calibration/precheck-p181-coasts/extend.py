"""Continue the same short runs through 210 Ma, including topology changes."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_replay import restored, prescribe, rotations
from scripts.earth_forced import drive
from scripts.plate_origins import monitor
from scripts.earth_start import comparison
from scripts.earth_history import read_earth
from masks import OUT, HISTORY
from score import files, metrics, KEYS

CASES = ('original','original-slabs','full-slabs','forward-slabs')
DATES = (230,220,210)


def run(name, *, new_case=False):
    root, prefix = files(name, 'prescribed')
    expected = None if new_case else np.load(prefix.with_suffix('.npy'))
    s, meta = restored(root,None,True)
    hosts = dict(zip(meta['initial_ids'],s.plates,strict=True))
    first = rotations(meta['initial_ids'])
    idx = equirect_nodes(s.g,720)
    folder = OUT/'extension'/name
    folder.mkdir()
    with (folder/'log.jsonl').open('x') as f:
        for i in range(41):
            age = 250-i
            extra = {}
            if 0 < i <= 10:
                q = prescribe(s,first[i-1])
                s.step()
                np.testing.assert_allclose([p.Q for p in s.plates],q,rtol=0,atol=1e-8)
            elif i > 10:
                hosts, extra = drive(s,hosts,HISTORY/'stages',age+1)
            st = s.state()
            volume = np.maximum(-s._surface[1],0)@s.g.area/1e9
            np.testing.assert_allclose(volume,1.335e9,rtol=1e-6)
            record = s.mantle.flow.record
            np.testing.assert_allclose(record.total_mass()+record.exited_kg,record.deposited_kg,rtol=1e-10)
            row = dict(**monitor(s,st),**extra,water=volume,sea=s.sea_level)
            if new_case:
                z = st['elevation_m']
                row.update(node=int(z.argmax()), above_km2=s.g.area[z > 8850].sum()/1e6)
            print(json.dumps(row,allow_nan=False),file=f,flush=True)
            if i <= 10 or age in DATES:
                m = reduce_grid(st['elevation_m'][idx],4)
                if i <= 10 and expected is not None:
                    np.testing.assert_array_equal(m,expected[i])
                if age in DATES or (new_case and i in (0,5,10)):
                    np.save(folder/f'{age}.npy',m)
            if not i % 10:
                print(name,age,round(row['peak']),round(row['minimum']),flush=True)


def evaluate():
    details = {}
    for name in CASES:
        root = OUT/'extension'/name
        checks = [json.loads(s) for s in (root/'log.jsonl').read_text().splitlines()]
        assert len(checks) == 41
        frames = {t:comparison(read_earth(t),np.load(root/f'{t}.npy')) for t in DATES}
        d = details[name] = dict(frames=frames,peak=max(r['peak'] for r in checks),
                                 minimum=min(r['minimum'] for r in checks))
        for mode in ('raw','marine'):
            result = np.mean([metrics(f['1'],mode) for f in frames.values()],axis=0)
            d[mode] = dict(zip(KEYS,result,strict=True))
            print(name,mode,*np.round(result,2))
    (OUT/'extension/score.json').write_text(json.dumps(details,indent=2,allow_nan=False))


if __name__ == '__main__':
    (OUT/'extension').mkdir()
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run, CASES))
    evaluate()
