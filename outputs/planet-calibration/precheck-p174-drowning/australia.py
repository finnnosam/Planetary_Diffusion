"""Accounting along a reconstructed Australian plate path, without tracking individual material."""
import argparse
import json

import numpy as np

from scripts.historical_start import reconstruction
from earth_trace import OUT, ROOT, restored
from frozen import load

DATES = (250, 240, 230, 210, 180, 150, 120, 100, 80, 60, 40, 20, 0)


def samples(g, model, t):
    import pygplates as pg
    r = model.get_rotation(float(t), 801, use_identity_for_missing_plate_ids=False)
    if not r:
        raise ValueError(f'No rotation at {t}')
    matrix = np.column_stack([(r*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])
    x, y, z = (g.xyz@matrix).T
    lat = np.degrees(np.arcsin(z.clip(-1,1)))
    lon = np.degrees(np.arctan2(y,x))
    return (lon>120)&(lon<145)&(lat>-30)&(lat<-20)


def terms(sim):
    w = sim.world
    z, _, level = sim.surface()
    assert sim.p['mantle_water_rule']=='lagged' and sim.p['lithosphere']=='thermal_age'
    sim.p['lithosphere'] = 'none'
    try:
        plain, _, sea = sim.surface()
        bare, _, sea_b = sim.surface(sed=np.zeros_like(w['sed']))
    finally:
        sim.p['lithosphere'] = 'thermal_age'
    fields = dict(basement=bare+sea_b-sim.dyn, cover=(plain+sea)-(bare+sea_b),
                  thermal=(z+level)-(plain+sea), dynamic=sim.dyn, water=-np.full_like(z, level))
    with np.load(OUT/'run'/f'surface{int(-sim.t):03}.npz') as d:
        np.testing.assert_allclose(sum(fields.values()), d['z'], atol=.01, rtol=0)
    return dict(**fields, height=z, thickness=w['thick'], sediment=w['sed'])


def study(dates):
    sim, _ = restored(ROOT, None, True)
    model, _ = reconstruction()
    a = sim.g.area
    results = {}
    for t in dates:
        load(sim,t)
        mask = samples(sim.g, model, t)
        cont = sim.world['cont']
        fields = terms(sim)
        def mean(x):
            return float(np.average(x[mask], weights=a[mask]))
        row = dict(nodes=int(mask.sum()), continent=100*mean(cont), wet=100*mean(fields['height']<=0),
                   **{k:mean(x) for k,x in fields.items()})
        if 0<t<=240:
            with np.load(ROOT/'stages'/f'{t:03}.npz') as data:
                row['plate_801_pct'] = 100*mean(data['owner']==801)
        results[t] = row
        print(t, *(f'{k}={round(x)}' for k,x in row.items()), flush=True)
    name = 'australia.json' if 0 in dates else 'early-box.json'
    (OUT/name).write_text(json.dumps(results,indent=2,allow_nan=False))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('dates',nargs='*',type=int)
    study(parser.parse_args().dates or DATES)
