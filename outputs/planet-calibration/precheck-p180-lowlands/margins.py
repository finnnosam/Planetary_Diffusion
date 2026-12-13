"""Compare moving paths on exchanged masks, using identical prescribed rotations."""
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from track import OUT


def read(name, step):
    with np.load(OUT/f'{name}-prescribed' / f'{step}.npz') as f:
        return {k: f[k] for k in ('cont','owner','j')}


def compare(g):
    a, b = (read(name, 0) for name in ('control','exchange'))
    np.testing.assert_array_equal(a['owner'], b['owner'])
    owner = a['owner']
    boundary = ((owner[g.nbr] != owner[:,None]) & (g.nbr >= 0)).any(axis=1)
    near = distance_to(boundary, g.nbr, g.dist, 301e3) <= 300e3
    masks = dict(added=b['cont'] & ~a['cont'], removed=a['cont'] & ~b['cont'], shared=a['cont'] & b['cont'])
    result = {}
    for i in (0, 5, 10):
        x, y = (read(name, i) for name in ('control','exchange'))
        j = x['j']
        assert (j >= 0).all()
        np.testing.assert_array_equal(j,y['j'])
        row = result[i] = dict(extra_km2=g.area[y['cont'] & ~x['cont']].sum()/1e6,
                               absent_km2=g.area[x['cont'] & ~y['cont']].sum()/1e6)
        for key, mask in masks.items():
            area = g.area[mask].sum()
            data = row[key] = dict(near_pct=100*g.area[mask & near].sum()/area)
            for variant, state in [('original', x), ('experimental', y)]:
                if (key, variant) in [('added','original'), ('removed','experimental')]:
                    continue
                changed = state['owner'][j] != owner
                ocean = ~state['cont'][j]
                data[variant] = dict(ocean_pct=100*g.area[mask & ocean].sum()/area,
                                     owner_pct=100*g.area[mask & changed].sum()/area,
                                     loss_km2=g.area[mask & ocean].sum()/1e6)
    return result


if __name__ == '__main__':
    result = compare(CubeSphere(217))
    print(json.dumps(result[10], indent=2))
    (OUT/'margins.json').write_text(json.dumps(result, indent=2, allow_nan=False))
