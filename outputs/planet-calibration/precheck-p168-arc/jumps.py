"""Pass 168. Summarize actual conversions recorded by scripts.arc_trace."""
import json
from pathlib import Path
import sys
import numpy as np


def stats(path):
    rows = json.loads(path.read_text())
    def values(key):
        return np.concatenate([r[key] for r in rows])
    start, delta, reset, sed, area = map(values, ('start', 'delta', 'reset', 'sediment', 'area'))
    assert np.isfinite([start, delta, reset, sed, area]).all() and (area > 0).all()
    sea = start > 0
    def loss(d):
        return 100*np.mean(start[sea]+d[sea] <= 0)
    jump = np.median(np.abs(delta))
    old = np.median(np.abs(reset))
    return dict(samples=len(delta), exposed=sea.sum(), reset_m=old, median_m=jump, reduction=100*(1-jump/old),
                p95_m=np.percentile(np.abs(delta), 95), drown_pct=loss(delta), reset_pct=loss(reset),
                deposit_m=np.average(np.maximum(sed, 0.), weights=area), net_m=np.average(sed, weights=area))


if __name__ == '__main__':
    for arm in ('reset', 'carry'):
        paths = sorted(Path(sys.argv[1]).glob(f'arc_load_rule-{arm}/seed*/arc_trace.json'))
        if not paths:
            raise ValueError('Expected development or pre-check run with PLANET_ARC_TRACE=1')
        data = [stats(p) for p in paths]
        print(arm, *(p.parent.name for p in paths))
        print('metric               mean   per world')
        for k in data[0]:
            x = [row[k] for row in data]
            print(f'{k:16} {np.mean(x):8.2f}', *(f'{v:8.2f}' for v in x))
