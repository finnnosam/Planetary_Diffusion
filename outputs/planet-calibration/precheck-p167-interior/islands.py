"""Pass 167. Break down raw shoreline crossings and track single-cell islands."""
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo
from planet_tectonics.graphops import components
from track import REF


def coast(geo, z):
    g, v = geo.g, geo.valid
    land = z > 0
    mask = v & land
    single = mask & ~land[geo.nb].any(axis=1)
    label = components(mask, g.nbr)
    a = np.bincount(label[mask], weights=g.area[mask])/1e12
    small = np.zeros(g.size, bool)
    small[mask] = a[label[mask]] < .1
    i, j = geo.ei, geo.ej
    edge = v[i] & v[j] & (land[i] != land[j])
    ends = np.where(land[i[edge]], i[edge], j[edge])
    row = {}
    for name, part in [('single', single), ('other', small & ~single), ('large', mask & ~small)]:
        row[name+'_count'] = np.unique(label[part]).size
        row[name+'_area_pct'] = 100*g.area[part].sum()/a.sum()/1e12
        row[name+'_edges'] = part[ends].sum()*1e12/geo.A
    assert np.all(small[single])
    assert np.isclose(sum(row[k] for k in row if k.endswith('_edges')), ends.size*1e12/geo.A)
    ix = np.flatnonzero(single)
    nb = g.nbr[ix]
    shallow = np.nanmedian(np.where(nb >= 0, z[nb], np.nan), axis=1) >= -200
    row.update(shallow=shallow.sum(), under200=(z[ix] < 200).sum(), under50=(z[ix] < 50).sum())
    return row, single, ix, shallow


def read(seed):
    g = CubeSphere(217)
    geo = Geo(g)
    folder = REF/f'seed{seed}'/'snapshots'
    series, matches = [], []
    previous = None
    for t in range(-40, 1, 5):
        frame = folder/f't{t:+07.1f}'
        q = {p['id']: np.array(p['Q']) for p in json.loads(
            frame.with_name(frame.name+'-plates.json').read_text())}
        with np.load(str(frame)+'.npz') as d:
            z, own, cont = d['elevation_m'], d['plate_id'], d['continental']
        row, single, ix, shallow = coast(geo, z)
        for name, group in [('shallow', shallow), ('deep', ~shallow)]:
            row[name+'_cont'] = cont[ix[group]].sum()
            row[name+'_ocean'] = (~cont[ix[group]]).sum()
        series.append(row)
        if previous is not None:
            start, pid, rot, shelf = previous
            target = np.zeros(len(start), int)
            present = np.isin(pid, list(q))
            for p in np.unique(pid[present]):
                take = pid == p
                target[take] = nearest_nodes(g, g.xyz[start[take]]@rot[p]@q[p].T)
            kept = present & (own[target] == pid)
            ring = np.column_stack((target, geo.nb[target]))
            same = own[ring] == pid[:, None]
            matches.append(np.column_stack((shelf, kept, z[target] > 0, single[target],
                                            (same & (z[ring] > 0)).any(1), (same & single[ring]).any(1))))
        previous = ix, own[ix], q, shallow
    x = np.vstack(matches)
    result = {k: np.mean([r[k] for r in series]) for k in series[0]}
    for name, group in [('all', np.ones(len(x), bool)), ('shallow', x[:, 0]), ('deep', ~x[:, 0])]:
        result[name+'_kept'] = x[group, 1].mean()
        for j, key in enumerate(('land', 'single', 'near_land', 'near_single'), 2):
            result[name+'_'+key] = x[group & x[:, 1], j].mean()
    return result


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '1'
    g = CubeSphere(217)
    with np.load(OUTPUTS/'planet-reference'/'earth-n217.npz') as d:
        earth = coast(Geo(g, ~ice_mask(g)), d['elevation_m'])[0]
    with ProcessPoolExecutor(2) as pool:
        rows = list(pool.map(read, range(1001, 1007)))
    print('measure                 Earth     mean      1001     1002     1003     1004     1005     1006')
    for key in rows[0]:
        x = [r[key] for r in rows]
        ref = f'{earth[key]:8.3f}' if key in earth else '       -'
        print(f'{key:22} {ref} {np.mean(x):8.3f}', *(f'{v:8.3f}' for v in x))
