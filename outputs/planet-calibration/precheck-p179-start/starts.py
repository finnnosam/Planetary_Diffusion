"""Paired frozen controls. Modern geometry uses only the initial surface solver."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
from unittest.mock import patch

import h5py
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_history import read_earth
from scripts.earth_relief import infer, install, sample, save, reconcile_coasts
from scripts.historical_start import historical
from scripts.plate_origins import monitor

OUT = Path('outputs/earth-start-179')
BASE = Path('outputs/earth-history-173')


def modern(g):
    path, = (DATA/'Muller2019').glob('**/*AgeGrid-0.nc')
    with h5py.File(path) as f:
        def index(axis, x):
            a = f[axis][:]
            return np.rint((x-a[0])/(a[1]-a[0])).astype(int)
        ages = f['z'][:][index('lat', np.degrees(np.arcsin(g.xyz[:, 2]))),
                         index('lon', np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0])))].astype(float)
    assert not np.any((ages < 0) | (ages > 1000))
    return ages, np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)


def check(s, st):
    row = monitor(s, st)
    v = np.maximum(-st['elevation_m'].astype(float), 0)@s.g.area/1e9
    assert s.p['water_volume_km3'] == 1.335e9
    np.testing.assert_allclose(v, 1.335e9, rtol=1e-6)
    return dict(**row, water=v, sea=s.sea_level)


def build(name):
    out = OUT/name
    out.mkdir(parents=True, exist_ok=True)
    arrays = dict(np.load(BASE/'initial.npz'))
    g = CubeSphere(217)
    today = name.startswith('modern')
    idx = equirect_nodes(g, 720)
    if today:
        arrays['ages'], etopo = modern(g)
        ref = reduce_grid(etopo[idx], 4)
    else:
        ref = read_earth(250)
    info = {}
    if name.endswith('exchange'):
        arrays['ages'], info = reconcile_coasts(g, arrays['ages'], ref)
    if name.endswith('margin'):
        arrays['ages'], info = reconcile_coasts(g, arrays['ages'], ref, 300e3)
    np.savez_compressed(out/'initial.npz', **arrays)
    s, meta = historical(out/'initial.npz', 0)
    if name.endswith('local'):
        goal = sample(ref, g.xyz[s.world['cont']])
        with patch('scripts.earth_relief.continental_heights', return_value=goal):
            thick, fit = infer(s, ref, spatial=True)
    else:
        thick, fit = infer(s, ref, spatial=True)
    install(s, thick, fit['sea_m'])
    st = s.state()
    z = st['elevation_m']
    if name == 'control':
        np.testing.assert_array_equal(z, np.load(BASE/'forced/250.npz')['elevation_m'])
    save(out, thick, fit)
    np.save(out/'z.npy', z)
    meta.update(changes={}, relief=fit, exchange=info, **check(s, st))
    (out/'initial.json').write_text(json.dumps(meta, indent=2, allow_nan=False))
    print(name, fit, info, meta['water'], flush=True)


if __name__ == '__main__':
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(build, [p+k for p in ('', 'modern-') for k in ('control', 'exchange', 'local', 'margin')
                              if not (OUT/(p+k)/'initial.json').exists()]))
