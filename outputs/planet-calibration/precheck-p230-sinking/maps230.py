"""Keep the same registered Earth and open-interface maps and add the new solver."""
import json
import numpy as np

from fixed230 import OUT, OLD, save
from sites229 import HISTORY
from maps228 import (CubeSphere, grid, Geo, equirect_nodes, reduce_grid, marine_surface,
                     terrain, AGES)
from trace228 import trace

CACHE = OUT/'maps'


def maps():
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    geo,earth = Geo(g),grid(180)
    CACHE.mkdir(exist_ok=True)
    combined = []
    with (OUT/'lagged/history.jsonl').open() as fp:
        done = {json.loads(line)['age'] for line in fp if line.strip()}
    for t in reversed(AGES):
        if t not in done:
            continue
        path = CACHE/f'{t:03}.npz'
        meta = path.with_suffix('.json')
        if not (meta.exists() and path.exists()):
            with np.load(HISTORY/'maps'/path.name) as prior:
                z,sea,display = prior['z'],prior['sea'],prior['earth_display']
            with np.load(OUT/'lagged'/path.name) as f:
                raw,sea[2] = f['z'].astype(float),f['sea'].item()
            reduced = reduce_grid(raw[idx],4).ravel()
            if t==250:
                np.testing.assert_array_equal(z[0,1],reduced.astype('f4'))
            z[:,2] = [reduced,marine_surface(reduced,earth)[0]]
            assert np.isfinite(z).all()
            rows = [r for r in json.loads((HISTORY/'maps'/meta.name).read_text()) if r['side']!='continuous']
            for r in rows:
                if r['side']=='lagged':
                    r['side'] = 'open'
            for i,(mode,h) in enumerate((('raw',raw),('marine',marine_surface(raw,g)[0]))):
                rows.append(dict(age=int(t),side='partial',mode=mode,grid='native',**geo.measures(h)))
                stats = terrain(z[i,2].reshape(180,360))
                stats['low_pct_land'] = stats.pop('bands_pct_land')[0]
                rows.append(dict(age=int(t),side='partial',mode=mode,grid='1deg',**stats))
            np.savez_compressed(path,z=z,sea=sea,earth_display=display)
            meta.write_text(json.dumps(rows,allow_nan=False,default=lambda v:v.item()))
        combined.extend(json.loads(meta.read_text()))
    for scale in ('native','1deg'):
        save(OUT/f'geography-{scale}.csv',[r for r in combined if r['grid']==scale])
    if len(done)==251:
        trace('lagged',points=OLD/'sites.npz',destination=OUT,history=OUT,cache=CACHE,map_column=2)
    else:
        print('Partial results to',min(done),'Ma')


if __name__=='__main__':
    maps()
