"""Build all alternatives from 250 Ma data, then evaluate at actual replay rotations."""
from pathlib import Path
import json
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from scripts.earth_history import read_earth
from scripts.earth_relief import reconcile_coasts, collision_risk, sample

OUT = Path('outputs/earth-coasts-181')
START = Path('outputs/earth-start-179')
TRACK = Path('outputs/earth-lowlands-180')
HISTORY = Path('outputs/earth-history-173')
SLABS = HISTORY/'prehistory/slabs.npz'


def controls(g, data, ref):
    c = np.isnan(data['ages'])
    owner = data['owner']
    z = sample(ref, g.xyz)
    added = ~c & (z > 0)
    front = collision_risk(g, owner, data['velocity'], c, z)
    reverse = collision_risk(g, owner, -data['velocity'], c, z)
    edge = ((owner[g.nbr] != owner[:, None]) & (g.nbr >= 0)).any(axis=1)
    distance = distance_to(edge, g.nbr, g.dist)
    order = np.flatnonzero(added)
    order = order[np.argsort(distance[order], kind='stable')]
    n = np.argmin(abs(np.r_[0.,np.cumsum(g.area[order])]-g.area[front].sum()))
    near = np.zeros_like(c)
    near[order[:n]] = True
    print('Distance cutoff km', distance[order[n-1]]/1000)
    return dict(full=None, forward=front, reverse=reverse, distance=near)


def build(g):
    data = dict(np.load(START/'control/initial.npz'))
    ref = read_earth(250)
    c = np.isnan(data['ages'])
    masks = dict(original=c)
    for name, protect in controls(g, data, ref).items():
        folder = OUT/name
        folder.mkdir()
        ages, meta = reconcile_coasts(g, data['ages'], ref, protect=protect)
        if name == 'full':
            np.testing.assert_array_equal(ages, np.load(START/'exchange/initial.npz')['ages'])
        masks[name] = np.isnan(ages)
        assert abs(g.area[c].sum()-g.area[masks[name]].sum()) < g.area.max()
        same = ~c & ~masks[name]
        np.testing.assert_array_equal(data['ages'][same], ages[same])
        np.savez_compressed(folder/'initial.npz', **dict(data, ages=ages))
        (folder/'mask.json').write_text(json.dumps(meta, indent=2))
        print(name, meta, flush=True)
    return data['owner'], masks


def check(g, owner, masks):
    rows = json.loads((TRACK/'original/replay.json').read_text())['prescribed']['series']
    old = json.loads((TRACK/'overlap.json').read_text())
    a = g.area/1e6
    result = {}
    for i in (0,5,10):
        claims = np.zeros((len(masks),g.size),np.int16)
        stack = np.array(list(masks.values()))
        for key, matrix in rows[i]['rotations'].items():
            idx = nearest_nodes(g,g.xyz@np.array(matrix))
            claims += (owner[idx] == int(key))*stack[:,idx]
        summary = result[i] = {}
        for k,name in enumerate(masks):
            multiple = np.maximum(claims[k]-1,0)@a
            summary[name] = dict(duplicate=multiple, union=(claims[k]>0)@a)
            if k < 2:
                np.testing.assert_allclose(multiple,old[str(i)]['duplicate'][k],atol=.1)
        print(i, {k:round(v['duplicate']) for k,v in summary.items()})
        np.savez_compressed(OUT/f'claims{i}.npz', **dict(zip(masks,claims,strict=True)))
    (OUT/'rigid.json').write_text(json.dumps(result, indent=2))


if __name__ == '__main__':
    OUT.mkdir()
    g = CubeSphere(217)
    check(g, *build(g))
