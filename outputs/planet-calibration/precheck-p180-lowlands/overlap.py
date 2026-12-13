"""Rigid overlap prediction without any plate physics, from the two initial masks."""
import json
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from margins import read
from track import OUT


def overlap(g):
    a, b = (read(name, 0) for name in ('control','exchange'))
    owner = a['owner']
    np.testing.assert_array_equal(owner,b['owner'])
    series = json.loads((OUT/'original'/'replay.json').read_text())['prescribed']['series']
    result = {}
    area = g.area/1e6
    for i in (0,5,10):
        count = np.zeros((3, g.size), dtype=int)
        masks = np.array([a['cont'], b['cont'], a['cont'] & b['cont']])
        for key, rotation in series[i]['rotations'].items():
            j = nearest_nodes(g, g.xyz@np.asarray(rotation))
            count += (owner[j] == int(key))*masks[:,j]
        total = count@area
        union = (count>0)@area
        duplicate = total-union
        if i == 0:
            np.testing.assert_array_equal(count, masks)
        actual = [area@read(name, i)['cont'] for name in ('control','exchange')]
        result[i] = dict(nominal=total.tolist(), union=union.tolist(), duplicate=duplicate.tolist(),
                         actual=actual, observed_gap=actual[0]-actual[1], overlap_gap=duplicate[1]-duplicate[0],
                         new_overlap=duplicate[1]-duplicate[2], removed_overlap=duplicate[0]-duplicate[2],
                         sampling_gap=(total[0]-total[1])-(masks[0]@area-masks[1]@area))
        np.savez_compressed(OUT/f'claims{i}.npz', counts=count.astype(np.uint8))
    return result


if __name__ == '__main__':
    result = overlap(CubeSphere(217))
    print(json.dumps(result, indent=2))
    (OUT/'overlap.json').write_text(json.dumps(result, indent=2, allow_nan=False))
