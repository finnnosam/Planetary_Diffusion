"""Compare fast and slow windows in the full sweep without a timing switch."""
from pathlib import Path
import sys

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_reviews.geography import wmedian
from scripts.preview_plates import DEVELOPMENT


def window(g, directory, center):
    rates = []
    for t in (center-5, center, center+5):
        with np.load(directory/f't{t:+07.1f}.npz') as state:
            inside = distance_to(~state['continental'], g.nbr, g.dist, 301e3) >= 300e3
            owner = state['plate_id']
            air = state['dynamic_topography_air_m'].astype(float)
            z = state['elevation_m'].astype(float)
        if t != center-5:
            mask = inside & last_inside & (owner == last_owner)
            w = g.area[mask]
            rates.append([np.sqrt(np.average((air[mask]-last_air[mask])**2, weights=w))/5,
                          wmedian(abs(z[mask]-last_z[mask]), w)/5])
        last_inside, last_owner, last_air, last_z = inside, owner, air, z
    return np.mean(rates, axis=0)


if __name__ == '__main__':
    g = CubeSphere(217)
    for arm in ('ease', 'arc'):
        root = Path(sys.argv[1])/f'residual_time-{arm}'
        pairs = np.array([[window(g, root/f'seed{s}'/'snapshots', t) for t in (-30, -10)]
                          for s in DEVELOPMENT])
        for i, label in enumerate(('air RMS', 'median absolute elevation')):
            delta = abs(pairs[:, 0, i]-pairs[:, 1, i])
            print(arm, label, 'fast/slow', pairs[:, :, i].mean(0).round(3),
                  'absolute gaps', delta.round(3), 'mean', round(delta.mean(), 3))
