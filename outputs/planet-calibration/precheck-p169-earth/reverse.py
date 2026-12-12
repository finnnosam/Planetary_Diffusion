"""Reverse the sample and include plate splits and Earth's deforming regions."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from scripts.earth_drift import (REFERENCE, SEEDS, AGES, CubeSphere, nearest_nodes, points, model_stage,
                                 snapshot, earth_stages)


def main():
    g = CubeSphere(217)
    x = points(2400)
    idx = nearest_nodes(g, x)
    rows = {'Earth': list(earth_stages(x, True))}
    for seed in SEEDS:
        events = json.loads((REFERENCE/f'seed{seed}/stats.json').read_text())['event_list']
        rows[str(seed)] = [dict(age=t, **model_stage(REFERENCE, seed, t, x, idx, events))
                           for t in range(250, 0, -10)]
        share = []
        for t in AGES:
            with np.load(snapshot(REFERENCE, seed, t)) as d:
                c = d['continental']
                area = np.bincount(d['plate_id'][c], weights=g.area[c])
                share.append(area.max()/area.sum())
        print(seed, 'largest share', np.round(share, 2))
        first = next((i for i, v in enumerate(share) if v < .8), None)
        if first is not None:
            print('first below 80%', AGES[first], 'recovery', max(share[first:]) >= .8)
    Path(__file__).with_name('reverse.json').write_text(json.dumps(rows, indent=2, allow_nan=False))
    for name, s in rows.items():
        x = [r['separation_km'] for r in s]
        print(name, 'all, early, recent, min coverage', np.round([np.mean(x), np.mean(x[:10]),
              np.mean(x[-4:]), min(r['coverage'] for r in s)], 3))


if __name__ == '__main__':
    main()
