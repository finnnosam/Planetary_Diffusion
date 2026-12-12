"""Journal 228. Lateral support for oceanic islands. Development controls only."""
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_reviews.crust_review import run_params
from planet_tectonics.graphops import components
from planet_tectonics.isostasy import ocean_depth, sediment_column
from planet_tectonics.lithosphere import submerged_increment
from planet_tectonics.params import SUBDUCTION
from track import REF


def evaluate(g, d, p):
    z, cont = d['elevation_m'], d['continental']
    islands = (z > 0) & ~cont
    labels = components(z > 0, g.nbr)
    a = np.bincount(labels[z > 0], weights=g.area[z > 0])/1e12
    ix = np.flatnonzero(islands)
    ix = ix[a[labels[ix]] < .1]
    nb = g.nbr[ix]
    levels = np.where(nb >= 0, z[nb], np.nan)
    single = np.nanmax(levels, axis=1) <= 0
    deep = np.nanmedian(levels, axis=1) < -200
    thick = d['crust_thickness_m'].astype(float)
    contrast = thick[ix]-np.nanmedian(np.where(nb >= 0, thick[nb], np.nan), axis=1)
    base = -ocean_depth(d['ocean_age_myr'][ix].astype(float), p)-float(d['sea_level_m'])
    height, mass, _ = sediment_column(d['sediment_m'][ix].astype(float), cont[ix], p)
    extra = thick[ix]-p['ocean_thick_m']
    air = extra*(1.-p['rho_crust']/p['rho_mantle'])+height-mass/p['rho_mantle']
    local = base+submerged_increment(base, air, p)+d['dynamic_topography_m'][ix]
    dist = distance_to(d['boundary_type'] == SUBDUCTION, g.nbr, g.dist, 251e3)[ix]
    owner = d['plate_id']
    continent = (nb >= 0) & cont[nb]
    same = owner[nb] == owner[ix, None]
    inversion = continent & (thick[nb] > thick[ix, None]) & (levels <= 0)
    return np.column_stack((deep & single, ~single, thick[ix], contrast, height, z[ix], local, dist,
                            continent.any(1), inversion.any(1), (inversion & same).any(1),
                            (inversion & ~same).any(1)))


def read(seed):
    g = CubeSphere(217)
    path = REF/f'seed{seed}'
    p = run_params(path)
    rows = []
    for t in range(-40, 1, 5):
        with np.load(path/f'snapshots/t{t:+07.1f}.npz') as d:
            rows.append(evaluate(g, d, p))
    x = np.vstack(rows)
    measures = []
    for j in (0, 1):
        m = x[x[:, j] == 1]
        assert len(m) > 0
        thick, contrast, sed, z, local, dist = m[:, 2:8].T
        measures.append([len(m)/9, *np.median(m[:, 2:7], axis=0), (contrast > 1000).mean(),
                         (local <= 0).mean(), ((local <= 0) & (contrast > 1000)).mean(), (dist <= 250e3).mean(),
                         *m[:, 8:].mean(0)])
    return measures


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '1'
    with ProcessPoolExecutor(2) as pool:
        results = np.array(list(pool.map(read, range(1001, 1007))))
    for j, name in enumerate(('deep oceanic singletons', 'other multi-cell oceanic island nodes')):
        print(name, 'count, thickness, contrast, sediment, elevation, local, contrast >1 km, lost, both, near, touches, inversion, same, different')
        print(results[:, j, 10:].round(3))
        print('mean', results[:, j].mean(0).round(3))
