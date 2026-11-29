r"""Earth on the model's grid (ETOPO on n = 217, outputs/planet-reference/earth-n217.npz) drawn as the planet maps are
(equirectangular, 360 columns, elevation_shading.CMAP / NORM, the same legend), for side-by-side reading. Run from the
repo root:  .venv\Scripts\python.exe outputs\planet-calibration\precheck-earth-map\earth_map.py [out.png]"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from planet_grid import fields
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_earth.reference import ice_mask
from planet_reviews.elevation_shading import CMAP, NORM, legend

out = sys.argv[1] if len(sys.argv) > 1 else 'outputs/planet-calibration/precheck-earth-map/earth_n217.png'
g = CubeSphere(217); a = g.area
e = np.load(OUTPUTS/'planet-reference'/'earth-n217.npz')['elevation_m'].astype(float)
ice = ice_mask(g)
idx = fields.equirect_nodes(g, 360)
fig, ax = plt.subplots(1, 1, figsize=(11, 5.4))
ax.imshow(CMAP(NORM(e[idx]))[..., :3], extent=(-180, 180, -90, 90), interpolation='nearest')
land = 100*a[e > 0].sum()/a.sum(); land_ni = 100*a[(e > 0) & ~ice].sum()/a[~ice].sum()
ax.set_title(f'Earth (ETOPO on the n = 217 grid, ice surface shown): land {land:.1f}% of the globe, '
             f'{land_ni:.1f}% with the ice regions left out', fontsize=10)
ax.set_xticks([]); ax.set_yticks([])
legend(fig, [ax])
fig.savefig(out, dpi=110, bbox_inches='tight')
print('map:', out)
