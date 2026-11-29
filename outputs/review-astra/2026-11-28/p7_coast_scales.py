"""Review probe 7 (28 Nov): coastline length by scale. Land-water crossings per Mkm^2 (the geography measure's axis
edges) on the raw land mask, with one-cell holes and islands removed, and after majority smoothing of the land mask
(eight-neighbour majority, 1 / 3 passes; a 46 / ~140 km low-pass of the shoreline), planet 0 Myr against Earth (ice
regions out). If the planet's excess survives smoothing it is the large-scale layout (seaways, inlets), not grid noise.
  .venv/Scripts/python.exe outputs/review-astra/2026-11-28/p7_coast_scales.py"""
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_earth.reference import ice_mask

ARM = Path('outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217)
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
i, k = np.where(g.axis & (np.arange(g.size)[:, None] < np.where(bad, -1, g.nbr)))
ei, ej = i, g.nbr[i, k]


def cross(land, valid):
    ev = valid[ei] & valid[ej]
    return float(((land[ei] != land[ej]) & ev).sum()/(g.area[valid].sum()/1e12))


def clean(land):
    hole = ~land & land[nb].all(1); isl = land & (~land[nb]).all(1)
    return (land | hole) & ~isl


def smooth(land, n):
    for _ in range(n):
        s = land[nb].sum(1)+land
        land = s >= 5          # 9 values (self + 8): majority
    return land


def row(name, land, valid):
    print(f'{name} | raw {cross(land, valid):.1f} | no 1-cell {cross(clean(land), valid):.1f} | majority x1 {cross(smooth(land, 1), valid):.1f} | x3 {cross(smooth(land, 3), valid):.1f} | land after x3 {g.area[smooth(land, 3) & valid].sum()/g.area[valid].sum():.3f}')


ice = ice_mask(g)
row('Earth', np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'] > 0, ~ice)
for sd in sorted(ARM.glob('seed*')):
    row(sd.name, np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'] > 0, np.ones(g.size, bool))
