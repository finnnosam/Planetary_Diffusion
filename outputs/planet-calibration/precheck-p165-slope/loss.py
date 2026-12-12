"""Read the six development root_flow.json files. Run with the development sweep directory."""
import argparse
import json
from pathlib import Path

import numpy as np


def measures(path):
    rows = json.loads(path.read_text())
    if [r['t'] for r in rows] != list(range(-40, 1)):
        raise ValueError(f'Expected 41 consecutive one Myr samples in {path}')

    def total(field, records=rows):
        return sum(r[field] for r in records)

    out = {}
    for km in (60, 65):
        initial = total(f'initial{km}')
        a, b = total(f'uniform{km}'), total(f'column{km}')
        out[f'initial{km}'] = initial/len(rows)
        out[f'uniform{km}'] = 100*a/initial if initial else np.nan
        out[f'column{km}'] = 100*b/initial if initial else np.nan
        out[f'saved{km}'] = 100*(1.-b/a) if a else np.nan
    if any('gap_loss60' not in r for r in rows[:-1]) or 'gap_loss60' in rows[-1]:
        raise ValueError('Expected both flanks of each gap except at 0 Myr')
    gross = total('gross60', rows[:-1])
    for name in ('unpinned60', 'gap_loss60'):
        out[name] = 100*total(name, rows[:-1])/gross if gross else np.nan
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    arm = parser.parse_args().sweep/'flow_slope-column'
    values = [measures(arm/f'seed{s}'/'root_flow.json') for s in range(1001, 1007)]
    print('Initial excess in million km³. Net losses as % of excess. Saved as % of uniform loss.')
    print('Unpinned and gap as % of gross column loss through -1 Myr on the same cells.')
    print('               1001     1002     1003     1004     1005     1006     mean')
    for key in values[0]:
        x = [v[key] for v in values]
        print(f'{key:11s}', *(f'{n:8.3f}' for n in x+[np.nanmean(x)]))
