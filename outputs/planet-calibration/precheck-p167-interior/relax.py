"""Journal 228. Six isolated erosion steps. No motion or new sediment sources."""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
from track import REF
sys.path.insert(0, os.getcwd())
from scripts.preview_surface import FrozenSurface
from scripts.preview_plates import measure
from planet_reviews.crust_review import run_params
from planet_reviews.geography import Geo
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.isostasy import loose_cap
from planet_tectonics.lithosphere import water_loaded_term
from planet_tectonics import surface


def together(z, dl, p, dyn, s0):
    return water_loaded_term(z, dl+dyn, p, 0., s0)-dyn


def read(seed):
    g = CubeSphere(217)
    geo = Geo(g)
    path = REF/f'seed{seed}'
    p = run_params(path)
    with np.load(path/'snapshots/t+0000.0.npz') as data:
        snap = dict(data)
    control = FrozenSurface(g, snap, p)
    control.baseline(snap, None)
    air = snap['dynamic_topography_air_m'].astype(float)
    k = p['rho_mantle']/(p['rho_mantle']-p['rho_water'])
    cap = loose_cap(snap['continental'], p)
    result = []
    for lag in (True, False):
        s = FrozenSurface(g, snap, p)
        s.sea_level = control.sea_level
        rows = []
        with patch.object(surface, 'water_loaded_term', water_loaded_term if lag else together):
            prev = None
            for step in range(7):
                if not lag:
                    s.dyn = air
                if step == 0:
                    r = dict(snap, elevation_m=s.elevation())
                    current = snap
                else:
                    if lag and step > 1:
                        s.dyn = air*np.where(s.z_last < 0., k, 1.)
                    s.btype = snap['boundary_type']
                    s.h_min, s.bound = g.spacing_min(), g.diffusion_bound()
                    s.world['orog'] = -snap['orogeny_age_myr'].astype(float)
                    s.world['rock'] = current['sediment_rock_m'].astype(float)
                    s.erosion_totals = dict(continental_eroded_m3=0., continental_deposited_m3=0., ocean_sediment_m3=0.)
                    dt, ds = s._erode(s.world['thick'])
                    s.world['thick'] += dt
                    s.world['sed'] += ds
                    rock = np.minimum(s.rock_after_erosion, s.world['sed'])
                    z, _, s.sea_level = s.surface()
                    r = dict(snap, elevation_m=z, crust_thickness_m=s.world['thick'],
                             sediment_rock_m=np.maximum(rock, s.world['sed']-cap))
                    current = r
                z = r['elevation_m']
                m = measure(geo, r)
                m['flips'] = 0. if prev is None else g.area[(prev > 0) != (z > 0)].sum()/1e12
                prev = z
                rows.append(m)
        result.append(rows)
    return result


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '2'
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(read, range(1001, 1007)))
    for key in rows[0][0][0]:
        x = np.array([[[r[key] for r in arm] for arm in pair] for pair in rows])
        print(key, 'lag / together')
        print(x.mean(axis=0).round(4))
        print('last changes', (x[:, 1, -1]-x[:, 0, -1]).round(4))
