"""Same late-window averages for several full Earth pairs. Pass paths to the atlas subdirectories."""
import json
from pathlib import Path
import sys

import numpy as np

MEASURES = ['land_pct', 'median_m', 'above_1km_pct_land', 'dry_step_m', 'small_pct_land', 'enclosed']


def report(dirs):
    tables = {}
    for path in dirs:
        free = json.loads((path.parent/'terrain.json').read_text())
        inputs = [r for r in free['frames'] if r['age'] <= 40]
        name = path.parent.name
        print(name, 'motion', free['model']['motion']['motion'], 'initial warnings', free['start_warnings'])
        ref = [r['1']['Earth'] for r in inputs]
        assert ref == tables.setdefault('Earth', ref) and len(ref) == 9
        model = [r['1']['model'] for r in inputs]
        tables[name+' free'] = model
        if (path/'metrics.json').exists():
            result = json.loads((path/'metrics.json').read_text())
            assert free['changes'] == result['changes']
            grid = [result['terrain']['1'][str(r['age'])] for r in inputs]
            assert ref == [row[0] for row in grid] and model == [row[1] for row in grid]
            tables[name+' '+result['forced_folder']] = [row[2] for row in grid]
    print(*MEASURES, 'and land at present')
    for reading in ('raw', 'marine'):
        for name, rows in tables.items():
            a = np.array([[r[reading][k] for k in MEASURES] for r in rows])
            print(reading, name, *a.mean(0).round(3), round(a[-1, 0], 3))


if __name__ == '__main__':
    report(list(map(Path, sys.argv[1:])))
