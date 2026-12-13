"""Rebuild columns per mask. Compare free and prescribed motion and paired future mantle draws."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import shutil
import sys
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_replay import restored, prescribe, rotations
from scripts.earth_history import read_earth
from scripts.earth_relief import infer, save
from scripts.historical_start import historical
from scripts.plate_origins import monitor
from masks import OUT, START, SLABS

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p180-lowlands'))
from priors import redraw


def prepare(name):
    mask = name.removesuffix('-slabs')
    folder = OUT/name
    slabs = None
    if mask != name:
        folder.mkdir()
        shutil.copyfile(OUT/mask/'initial.npz', folder/'initial.npz')
        slabs = shutil.copyfile(SLABS, folder/'slabs.npz')
    s, meta = historical(folder/'initial.npz', 0, slabs=slabs)
    thick, fit = infer(s, read_earth(250), spatial=True)
    save(folder, thick, fit)
    info = json.loads((OUT/mask/'mask.json').read_text())
    (folder/'initial.json').write_text(json.dumps(dict(**meta, relief=fit, changes={}, coast_fit=info),indent=2))
    print(name,'fit',fit['volume_change_pct'],flush=True)


def run(job):
    name, mode = job
    folder = OUT/name
    forced = mode != 'free'
    s, meta = restored(folder, None, forced)
    if mode.startswith('draw'):
        redraw(s.mantle,int(mode[-1]),meta['inherited_slabs'])
    stages = rotations(meta['initial_ids']) if forced else None
    index = equirect_nodes(s.g,720)
    maps, series = [], []
    for i in range(11):
        if i:
            if forced:
                q = prescribe(s,stages[i-1])
            s.step()
            if forced:
                assert not s.events
                np.testing.assert_allclose([p.Q for p in s.plates], q, atol=1.e-8, rtol=0)
        st = s.state()
        row = monitor(s,st)
        v = np.maximum(-s._surface[1],0)@s.g.area/1e9
        assert s.p['water_volume_km3'] == 1.335e9
        np.testing.assert_allclose(v,1.335e9,rtol=1e-6)
        record = s.mantle.flow.record
        np.testing.assert_allclose(record.total_mass()+record.exited_kg, record.deposited_kg,rtol=1e-10)
        series.append(dict(**row, water=v, sea=s.sea_level))
        maps.append(reduce_grid(st['elevation_m'][index],4))
    np.save(folder/f'{mode}.npy',maps)
    (folder/f'{mode}.json').write_text(json.dumps(series,indent=2,allow_nan=False))
    print(name,mode,'peak/min',max(r['peak'] for r in series),min(r['minimum'] for r in series),
          'continent',series[-1]['continent'],'sea',series[-1]['sea']-series[0]['sea'],flush=True)


if __name__ == '__main__':
    names = sys.argv[1:] or ['forward','distance']
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(prepare, [n for n in names if not (OUT/n/'initial.json').exists()]))
        modes = ('prescribed','free','draw1','draw2') if sys.argv[1:] else ('prescribed','free')
        list(pool.map(run, [(n,m) for m in modes for n in names if not (OUT/n/f'{m}.json').exists()]))
