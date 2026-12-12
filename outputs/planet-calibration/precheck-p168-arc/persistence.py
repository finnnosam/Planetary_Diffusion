"""Journal 229. Run with the development sweep path. Reuse pass 167 definitions."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p167-interior'))
import islands
import pairs


def read(folder, seed):
    islands.REF = pairs.REF = folder
    a = islands.read(seed)
    b = pairs.read(seed)
    return [a[k] for k in ('single_count', 'deep_ocean', 'shallow_cont', 'single_edges', 'other_edges',
                           'large_edges', 'all_kept', 'all_single', 'all_near_single')] + list(b['switch grow'])


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '1'
    for rule in ('reset', 'carry'):
        folder = Path(sys.argv[1])/f'arc_load_rule-{rule}'
        with ProcessPoolExecutor(4) as pool:
            rows = np.array(list(pool.map(read, [folder]*6, range(1001, 1007))))
        print(rule, 'mean and individual seeds')
        for key, x in zip(('singletons', 'deep_ocean', 'shallow_cont', 'single_edges', 'other_edges', 'large_edges',
                           'all_kept', 'all_single', 'all_near_single', 'switch_grow', 'crust_gain', 'fall',
                           'fall2', 'fall5', 'drown', 'bulk_gain'), rows.T):
            print(f'{key:18} {x.mean():9.3f}', *(f'{v:9.3f}' for v in x))
