"""Pass 167. Check the observed 5 Myr changes near the arc transition."""
import os
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from track import REF


def frames(path):
    for t in range(-40, 1, 5):
        tag = f't{t:+07.1f}'
        file = path/'snapshots'
        q = {p['id']: np.array(p['Q']) for p in json.loads((file/f'{tag}-plates.json').read_text())}
        with np.load(file/f'{tag}.npz') as d:
            yield (q, d['plate_id'], d['continental'], d['crust_thickness_m'],
                   d['elevation_m'], d['sediment_bulk_m'])


def read(seed):
    g = CubeSphere(217)
    path = REF/f'seed{seed}'
    p = run_params(path)
    iterator = frames(path)
    prev = next(iterator)
    parts = []
    for frame in iterator:
        q, own, cont, thick, z, sed = prev
        rot, target, new_cont, new_thick, new_z, new_sed = frame
        start = np.flatnonzero(~cont & (thick >= p['arc_buoyant_thick_m']) &
                              (thick < p['arc_to_continent_thick_m']))
        for k in np.unique(own[start]):
            if k not in rot:
                continue
            i = start[own[start] == k]
            change = q[k]@rot[k].T
            j = nearest_nodes(g, g.xyz[i]@change)
            good = (target[j] == k) & (nearest_nodes(g, g.xyz[j]@change.T) == i)
            i, j = i[good], j[good]
            parts.append(np.column_stack((new_cont[j], new_thick[j]-thick[i], z[i], new_z[j], new_sed[j]-sed[i])))
        prev = frame
    switch, gain, z, end, sediment = np.vstack(parts).T
    result = {}
    for changed in (1, 0):
        for growth in (False, True):
            key = ('switch' if changed else 'ocean')+(' grow' if growth else '')
            keep = (switch == changed) & ((gain > 0) if growth else True)
            assert keep.any() and (keep & (z > 0)).any()
            drop = z[keep]-end[keep]
            result[key] = np.array([keep.sum(), np.median(gain[keep]), np.median(drop),
                                    (drop >= 2000).mean(), (drop >= 5000).mean(),
                                    (end[keep & (z > 0)] <= 0).mean(), np.median(sediment[keep])])
    return result


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '1'
    with ProcessPoolExecutor(2) as pool:
        data = list(pool.map(read, range(1001, 1007)))
    print('Mean of seeds. Pairs, thickness gain, fall, fall >=2 km, >=5 km, drowning, sediment gain.')
    for k in data[0]:
        rows = np.array([r[k] for r in data])
        print(k, np.round(rows.mean(0), 3))
        print('per seed N', rows[:, 0].astype(int), 'falls >=2 km', np.round(rows[:, 3], 3))
