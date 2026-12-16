"""Common one-degree geography and a registered, display-only atlas."""
import json
import sys

import numpy as np

from run228 import ARMS, OUT
from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid, terrain
from planet_reviews.geography import Geo, marine_surface
from scripts.earth_event_atlas import save
from scripts.earth_history import read_earth
from scripts.earth_frame import comparison_maps

AGES = np.arange(0,251,5)
CACHE = OUT/'maps'


def history(arm):
    return [json.loads(s) for s in (OUT/arm/'history.jsonl').read_text().splitlines() if s]


def checks():
    p,q = [json.loads((OUT/a/'params.json').read_text()) for a in ARMS]
    assert (p.pop('mantle_water_rule'),q.pop('mantle_water_rule')) == ARMS and p==q
    with np.load(OUT/ARMS[0]/'250.npz') as a, np.load(OUT/ARMS[1]/'250.npz') as b:
        for k in ('live','ids','Q','z','sea','cont'):
            np.testing.assert_array_equal(a[k],b[k])
    records = []
    for arm in ARMS:
        rows = history(arm)
        assert [r['age'] for r in rows]==list(range(250,-1,-1))
        assert all(r['network_rule']=='persist' and r['crossing_rule']=='material'
                   and r['advect_domains'] for r in rows if r['age']<240)
        water = np.array([r['water'] for r in rows])
        np.testing.assert_allclose(water,p['water_volume_km3'],rtol=1e-7)
        peak = max(rows,key=lambda r:r['peak'])
        pre = max(rows[1:],key=lambda r:r['before_erosion']['peak_m'])
        records.append(dict(arm=arm,samples=len(rows),max_water_error_km3=abs(water-p['water_volume_km3']).max(),
                            peak=peak['peak'],peak_age=peak['age'],peak_before=pre['before_erosion']['peak_m'],
                            pre_age=pre['age'],min_crust=min(r['minimum'] for r in rows),
                            final_sea=rows[-1]['sea'],final_peak=rows[-1]['peak']))
    save(OUT/'checks.csv',records)


def build(start=0):
    CACHE.mkdir(exist_ok=True)
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    earth_grid = grid(180)
    geo = Geo(g)
    ages = AGES[AGES>=start]
    inputs = [read_earth(int(t)) for t in ages]
    rows = []
    for t,earth,(registered,angle) in zip(ages, inputs, comparison_maps(ages,inputs), strict=True):
        frame = CACHE/f'{t:03}.npz'
        meta = frame.with_suffix('.json')
        if frame.exists() and meta.exists():
            rows.extend(json.loads(meta.read_text()))
            continue
        maps = [earth.ravel()]
        metrics = []
        seas = [np.nan]
        for arm in ARMS:
            with np.load(OUT/arm/f'{t:03}.npz') as d:
                raw = d['z'].astype(float)
                maps.append(reduce_grid(raw[idx],4).ravel())
                for mode,v in [('raw',raw),('marine',marine_surface(raw,g)[0])]:
                    metrics.append(dict(age=int(t),side=arm,mode=mode,grid='native',**geo.measures(v)))
                seas.append(float(d['sea']))
        z = np.stack((maps,[marine_surface(v,earth_grid)[0] for v in maps]))
        assert np.isfinite(z).all()
        for j,side in enumerate(('Earth',*ARMS)):
            for m,mode in enumerate(['raw','marine']):
                h = z[m,j]
                stats = terrain(h.reshape(180,360))
                stats['low_pct_land'] = stats.pop('bands_pct_land')[0]
                metrics.append(dict(age=int(t),side=side,mode=mode,grid='1deg',**stats))
        np.savez_compressed(frame,z=z.astype('f4'),earth_display=registered.astype('f4'),angle=angle,sea=seas)
        meta.write_text(json.dumps(metrics,allow_nan=False,default=lambda v:v.item()))
        rows.extend(metrics)
        if t%50==0:
            print('maps',t,flush=True)
    if start==0:
        checks()
        for name in ['native','1deg']:
            save(OUT/f'geography-{name}.csv',[r for r in rows if r['grid']==name])


if __name__=='__main__':
    build(int(sys.argv[1]) if len(sys.argv)>1 else 0)
