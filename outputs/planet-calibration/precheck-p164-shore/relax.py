"""One erosion step on frozen endpoint columns, no motion, no new forcing. Journal 225."""
import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo
from planet_tectonics.sim import PlateSim


def read(sim, d):
    sim.t = 0.
    sim.btype = d['boundary_type']
    sim.sea_level = float(d['sea_level_m'])
    sim.dyn = d['dynamic_topography_m'].astype(float)
    sim.world = dict(cont=d['continental'], thick=d['crust_thickness_m'].astype(float),
                     born=-d['crust_age_myr'].astype(float), therm=-d['lithosphere_age_myr'].astype(float),
                     orog=-d['orogeny_age_myr'].astype(float), sed=d['sediment_m'].astype(float),
                     rock=d['sediment_rock_m'].astype(float))


def islands(geo, z):
    return (z > 0) & (z[geo.nb] <= 0).all(1)


def relax(sim, geo):
    w = sim.world
    dt, ds = sim._erode(w['thick'])
    start = sim.z_last
    work = start + sim.erode_dz
    end = sim.elevation(w['thick'] + dt, w['sed'] + ds)
    i = islands(geo, start)
    nb = geo.nb[i]
    keep = i & islands(geo, end)
    row = {}
    for name, z in zip(('start', 'work', 'end'), (start, work, end)):
        v = geo.measures(z)
        row[name] = [v['islands'], v['holes'], v['crossings'], v['lowflat4'], v['low_far300']]
    row['kept at work, end'] = [(i & islands(geo, work)).sum(), keep.sum()]
    for name, x in [('height', start[i]), ('depth', -start[nb].mean(1)), ('solid', w['sed'][i]),
                    ('loose', (w['sed']-w['rock'])[i]), ('cut', (work-start)[i]),
                    ('feedback', (end-work)[i]), ('persisting', start[keep])]:
        row[name] = np.percentile(x, [10, 25, 50, 75, 90])
    return row


if __name__ == '__main__':
    arm = OUTPUTS/'planet-calibration'/'sweep-20261207-121816'/'merge_weld-shares_thermal_water_rule-below'
    geo = Geo(CubeSphere(217))
    sim = PlateSim(geo.g, seed=1001, params={'threads': 2, 'water_load_rule': 'column'})
    rows = []
    for seed in range(1001, 1007):
        with np.load(arm/f'seed{seed}/snapshots/t+0000.0.npz') as d:
            read(sim, d)
        rows.append(relax(sim, geo))
        print(seed, [r[0] for r in list(rows[-1].values())[:3]])
    for k in rows[0]:
        print(k, np.mean([r[k] for r in rows], axis=0).round(2))
