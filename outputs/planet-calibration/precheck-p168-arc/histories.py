"""How long do two versions of the same world retain a common plate configuration?"""
from pathlib import Path
import sys
import numpy as np
from planet_grid.sphere_graph import CubeSphere


def read(sweep, g, seed):
    paths = [sweep/f'arc_load_rule-{law}'/f'seed{seed}/snapshots' for law in ('reset', 'carry')]
    results = {}
    for file in paths[0].glob('t*.npz'):
        with np.load(file) as a, np.load(paths[1]/file.name) as b:
            results[float(a['time_myr'])] = [g.area[a[k] == b[k]].sum()/g.area.sum() for k in ('plate_id', 'continental')]
    return results


if __name__ == '__main__':
    g = CubeSphere(217)
    data = [read(Path(sys.argv[1]), g, seed) for seed in range(1001, 1007)]
    for t in sorted(data[0]):
        x = np.array([row[t] for row in data])
        print(int(t), 'median', np.median(x, axis=0).round(3), 'min', x.min(0).round(3))
        if t in (-40, 0):
            print(x.round(3))
