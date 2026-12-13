"""Partition dry locations missed at 240 Ma. Fixed coordinates, not material trajectories."""
import json
import numpy as np
from planet_reviews.atlas_terrain import grid
from planet_reviews.geography import marine_surface
from starts import OUT, read_earth

g = grid(180)
a = g.area
data = {}
score = json.loads((OUT/'score.json').read_text())
for mode in ('raw', 'marine'):
    def surface(z):
        return z.ravel() if mode == 'raw' else marine_surface(z.ravel(), g)[0]

    ref = surface(read_earth(240))
    for name in ('control', 'exchange', 'margin'):
        model = surface(np.load(OUT/name/'prescribed.npy')[-1])
        missing = (ref > 0) & (model <= 0)
        total = a[missing].sum()
        target = score[name]['prescribed']['240']['1']['land_errors'][mode]
        np.testing.assert_allclose(total/a.sum()*100, target['missed_pct'])
        for age in (250, 245):
            earlier = surface(read_earth(age))
            wet = earlier <= 0
            row = dict(missed_pct_globe=total/a.sum()*100,
                       emerged_pct_globe=a[wet & (ref > 0)].sum()/a.sum()*100,
                       previously_wet_pct_missed=a[missing & wet].sum()/total*100,
                       shallow_pct_missed=a[missing & wet & (earlier >= -200)].sum()/total*100)
            key = f'{mode} {name} {age}'
            data[key] = row
            print(key, *(round(x, 2) for x in row.values()))
(OUT/'emergence.json').write_text(json.dumps(data, indent=2, allow_nan=False))
