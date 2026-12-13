"""Read fixed limits for the direct retirement experiments."""
import json
from pathlib import Path
import sys

import numpy as np


def read(name):
    return json.loads(Path(__file__).with_name(name+'.json').read_text())


def report(data):
    base = data['original']
    control = [r for window in base for r in window]
    ref = np.mean([row['mismatch'] for row in control])
    for key, windows in data.items():
        rows = [r for window in windows for r in window]
        assert [r['arrival'] for r in rows] == [r['arrival'] for r in control]
        ok = sum(max(r['high'] for r in x)-8850. <= .5*(max(r['high'] for r in y)-8850.)
                 for x, y in zip(windows, base))
        residual = max(max(r.get(k, 0.) for k in ('direct_crust', 'direct_sed', 'crust', 'sediment')) for r in rows)
        print(key, 'peak passes', ok, 'min', min(r['minimum'] for r in rows), 'residual', residual,
              'mismatch, delta', np.mean([r['mismatch'] for r in rows]), np.mean([r['mismatch'] for r in rows])-ref)
        print('tower', any(x['peak'] > max(8850., y['peak']) for x, y in zip(rows, control)),
              'moved km²', round(sum(r['moved'] for r in rows)),
              'direct km²', round(sum(r.get('direct_km2', 0.) for r in rows)))
        for k in ('high', 'cut', 'peak', 'excess', 'eroded', 'material'):
            if k not in rows[0]:
                continue
            fn = max if k in ('high', 'cut', 'peak', 'material') else sum
            print(k, [round(fn(r[k] for r in w), 1) for w in windows], 'total', round(fn(r[k] for r in rows), 1))


if __name__ == '__main__':
    data = {}
    for name in sys.argv[1:]:
        data.update(read(name))
    report(data)
