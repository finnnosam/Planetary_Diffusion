"""Distinguish a common-land height change from a change in exposure."""
import json
import numpy as np

from planet_reviews.atlas_terrain import wmedian, weights
from scripts.earth_history import CubeSphere, equirect_nodes, reduce_grid
from long import LONG, PAIR


def exposure():
    index = equirect_nodes(CubeSphere(217), 720)
    area = np.broadcast_to(weights(180), (180,360))
    terrain = json.loads((LONG/'comparison/metrics.json').read_text())['terrain']['1']
    summary = []
    for t in (40,30,20,10,0):
        fields = []
        for name in PAIR:
            with np.load(LONG/name/f'{t:03}.npz') as d:
                fields.append(reduce_grid(d['elevation_m'][index], 4))
        both = (fields[0]>0)&(fields[1]>0)
        vals = []
        for i,z in enumerate(fields):
            dry = z>0
            only = dry & ~both
            median = wmedian(z[dry], area[dry])
            np.testing.assert_allclose(median, terrain[str(t)][i+1]['raw']['median_m'])
            vals.append([median, wmedian(z[both], area[both]), wmedian(z[only], area[only]),
                         100*area[only].sum()/area.sum(), 100*area[only & (z<=200)].sum()/area[only].sum()])
        print(t, np.round(vals,2))
        summary.append(vals)
    print('mean', np.mean(summary,axis=0).round(2))


if __name__ == '__main__':
    exposure()
