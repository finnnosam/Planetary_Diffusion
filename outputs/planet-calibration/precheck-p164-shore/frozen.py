"""Journal 225. Approximate frozen change on pass 156 development endpoints."""
from pathlib import Path
import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo
from planet_tectonics.isostasy import sea_level_for_volume
from planet_tectonics.lithosphere import elevation_term, water_loaded_term
from planet_tectonics.params import PARAMS as p


def compare(geo, snap):
    g = geo.g
    z = snap['elevation_m'].astype(float)
    dyn = snap['dynamic_topography_m'].astype(float)
    air = snap['dynamic_topography_air_m'].astype(float)
    dl = elevation_term(snap['lithosphere_age_myr'].astype(float), p)
    base = z + water_loaded_term(z, -dl, p) - dyn
    new = base + water_loaded_term(base, air + dl, p)
    new -= sea_level_for_volume(new, g.area, p['water_volume_km3']*1e9)
    c = snap['continental']
    for v in (z, new):
        r = geo.measures(v)
        i = (v > 0) & (v[geo.nb] <= 0).all(1)
        r['on_cont'] = (i & c).sum()
        r['lone_cont'] = (i & c & ~c[geo.nb].any(1)).sum()
        r['among_cont'] = (i & c[geo.nb].all(1)).sum()
        r['air_positive'] = (i & (air > 0)).sum()
        r['high'] = 100*g.area[v >= 4000].sum()/g.area[v > 0].sum()
        yield r


if __name__ == '__main__':
    arm = OUTPUTS/'planet-calibration'/'sweep-20261207-121816'/'merge_weld-shares_thermal_water_rule-below'
    geo = Geo(CubeSphere(217))
    rows = []
    for seed in range(1001, 1007):
        with np.load(Path(arm, f'seed{seed}/snapshots/t+0000.0.npz')) as snap:
            rows.append(list(compare(geo, snap)))
    for k in rows[0][0]:
        v = np.array([[r[k] for r in pair] for pair in rows])
        print(k, v.mean(0).round(3), 'paired changes', np.diff(v).ravel().round(3))
