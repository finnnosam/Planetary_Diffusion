"""Compare high terrain with modern Earth averaged onto the same native grid."""
import json
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_reviews.atlas_terrain import reduce_grid
from masks import OUT, CubeSphere


def measure(g, loc, z):
    # peaks.py retains every node above 4 km. Only use thresholds above that.
    node = int(loc[z.argmax()])
    within = g.xyz @ g.xyz[node] >= np.cos(100e3 / g.radius)
    area = g.area / 1e6
    return dict(node=node, peak_m=float(z.max()), cell_km2=area[node],
                circle_km2=area[within].sum(),
                circle_over6000_km2=area[loc[within[loc] & (z > 6000)]].sum(),
                **{f'over{h}_km2':area[loc[z > h]].sum() for h in (6000, 7000, 8000, 8850)})


if __name__ == '__main__':
    g = CubeSphere(217)
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as f:
        z = f['elevation_m']
    earth = measure(g, np.arange(g.size), z)
    earth['peak_1deg_m'] = float(reduce_grid(z[equirect_nodes(g, 720)], 4).max())
    print('Earth', earth)
    rows = {'earth':earth}
    for name in ('original-slabs', 'full-slabs', 'forward-slabs'):
        folder = OUT/'extension'/name
        logs = {int(-r['t']):r['peak'] for r in
                map(json.loads, (folder/'log.jsonl').read_text().splitlines())}
        series = rows[name] = {}
        for age in range(238,209,-1):
            with np.load(folder/f'peak{age}.npz') as f:
                row = series[age] = measure(g, f['loc'], f['z'])
            assert row['peak_m'] == logs[age]
            if age == 220:
                row['peak_1deg_m'] = float(np.load(folder/'220.npy').max())
            if age in (221, 220, 217, 213):
                print(name, age, *[round(v) for v in row.values()])
        print(name, 'frames per threshold',
              {k:sum(r[k] > 0 for r in series.values()) for k in earth if k.startswith('over')})
    (OUT/'resolution.json').write_text(json.dumps(rows, indent=2, allow_nan=False))
