"""Pass 167. Plate-coordinate interior cohort. Run at repository root."""
import json
import os
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_reviews.geography import marine_surface
from planet_reviews.crust_review import run_params
from planet_tectonics.isostasy import sediment_column

REF = OUTPUTS/'planet-calibration'/'sweep-20261211-174751'/'water_load_rule-displaced'


def far(g, mask):
    return distance_to(mask, g.nbr, g.dist, 301e3) >= 300e3


def read(seed, folder=REF):
    g = CubeSphere(217)
    path = folder/f'seed{seed}'
    p = run_params(path)
    rows = []
    for t in range(-40, 1, 5):
        tag = f't{t:+07.1f}'
        plates = json.loads((path/'snapshots'/f'{tag}-plates.json').read_text())
        q = {pl['id']: np.array(pl['Q']) for pl in plates}
        with np.load(path/'snapshots'/f'{tag}.npz') as d:
            own, cont = d['plate_id'], d['continental']
            if not rows:
                start = np.flatnonzero(cont & far(g, ~cont))
                area, pid = g.area[start], own[start]
                frame = {k: (pid == k, g.xyz[start[pid == k]]@q[k]) for k in np.unique(pid)}
                live = np.ones(start.size, bool)
                crust = d['crust_thickness_m'][start]
            ix = np.zeros(start.size, int)
            for k, (take, local) in frame.items():
                if k not in q:
                    live[take] = False
                else:
                    ix[take] = nearest_nodes(g, local@q[k].T)
            live &= cont[ix] & (own[ix] == pid)
            z = d['elevation_m'].astype(float)
            marine = marine_surface(z, g)[0]
            sed = d['sediment_m'][ix].astype(float)
            h, load, _ = sediment_column(sed, np.ones_like(sed, bool), p)
            air = d['dynamic_topography_air_m'][ix].astype(float)
            rows.append(dict(live=live.copy(), z=z[ix], far=far(g, z <= 0)[ix],
                             marine=marine[ix], dry=far(g, marine <= 0)[ix],
                             bulk=h, sed=sed, rock=d['sediment_rock_m'][ix].astype(float),
                             support=h-load/p['rho_mantle'], air=air, wet=d['dynamic_topography_m'][ix]-air,
                             sea=np.full(ix.size, -float(d['sea_level_m']))))
    f = {k: np.stack([r[k] for r in rows]) for k in rows[0]}
    live = f['live']
    out = {'retained': area[live[-1]].sum()/area.sum()}
    low = (f['z'] > 0) & (f['z'] < 200)
    for km in (30, 35, 40):
        band = live[-1] & (crust >= km*1000) & (crust < (km+5)*1000)
        def avg(x):
            return np.average(x[band], weights=area[band])
        out[f'area{km}'] = area[band].sum()/1e12
        for k in ('bulk', 'sed', 'rock'):
            out[f'{k}{km}'] = avg(f[k][0])
            out[f'change_{k}{km}'] = avg(f[k][-1]-f[k][0])
        out[f'ever{km}'] = avg(low.any(0))
        out[f'occupancy{km}'] = avg(low.mean(0))
    for label, z, far_mask in [('all', f['z'], live), ('inland', f['z'], f['far']),
                               ('marine', f['marine'], f['dry'])]:
        current = (z > 0) & (z < 200.) & far_mask & live
        take = current[:-1] & live[1:]
        weights = take*area
        for k, cond in [('stays', current[1:]), ('up', z[1:] >= 200.), ('down', z[1:] <= 0.),
                        ('near', (z[1:] > 0) & (z[1:] < 200.) & ~far_mask[1:])]:
            out[f'{label}_{k}'] = (weights*cond).sum()/weights.sum()
        if label != 'marine':
            dz = np.diff(z, axis=0)
            w = weights*((z[1:] <= 0.) | (z[1:] >= 200.))
            total = (w*dz**2).sum()
            for k in ('support', 'air', 'wet', 'sea'):
                out[f'{label}_{k}'] = (w*dz*np.diff(f[k], axis=0)).sum()/total
    return out


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '2'
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else REF
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(read, range(1001, 1007), [folder]*6))
    for k in rows[0]:
        values = [r[k] for r in rows]
        print(f'{k:20} {np.mean(values):8.3f}   ', *(f'{v:8.3f}' for v in values))
