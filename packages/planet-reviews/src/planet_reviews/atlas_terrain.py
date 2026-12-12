"""Read the actual atlas pixels before colour banding. Independent of historical data."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import expand_arms, marine_surface, wmedian
from planet_tectonics.graphops import components


def weights(n):
    return np.sin(np.pi*(np.arange(n)+.5)/n)[:, None]


def reduce_grid(z, k):
    """Area-weighted blocks on a regular cell-centred latitude/longitude grid."""
    h, w = z.shape[-2:]
    a = weights(h)
    return ((a*z).reshape(*z.shape[:-2], h//k, k, w//k, k).sum(axis=(-3, -1))
            / (a.reshape(h//k, k).sum(axis=1, keepdims=True)*k))


@lru_cache(maxsize=4)
def grid(n):
    """Eight neighbours. Across either pole, return on the opposite meridian."""
    y, x = np.indices((n, 2*n))
    cols = []
    for dy in (-1, 0, 1):
        row = y+dy
        shift = n*((row < 0) | (row >= n))
        for dx in (-1, 0, 1):
            if dx or dy:
                cols.append((np.clip(row, 0, n-1)*2*n+(x+dx+shift)%(2*n)).ravel())
    a = np.broadcast_to(weights(n), x.shape).ravel()
    return SimpleNamespace(nbr=np.stack(cols, axis=1), area=a*(4*np.pi*6371**2/a.sum()))  # km²


def shoreline(z, fraction):
    """Move the waterline only, choosing the closest dry area on this finite grid."""
    a = grid(len(z)).area
    order = np.argsort(z.ravel())
    cum = np.cumsum(a[order])
    target = (1-fraction)*cum[-1]
    v = z.ravel()[order]
    ends = np.flatnonzero(v[1:] != v[:-1])
    i = ends[np.argmin(abs(cum[ends]-target))]
    return float((v[i]+v[i+1])/2)


def terrain(z):
    """Areas refer to the globe unless marked as a share of land. Zero is wet."""
    n = len(z)
    if z.shape != (n, 2*n) or not np.isfinite(z).all() or not z.min() <= 0 < z.max():
        raise ValueError('Expected a finite 2:1 map with both water and land')
    g = grid(n)
    a = g.area
    v = z.ravel()
    dry = v > 0
    land = a[dry].sum()

    def sizes(mask):
        ids = components(mask, g.nbr)[mask]
        return np.bincount(ids, weights=a[mask]), int((np.bincount(ids) == 1).sum())

    masses, islands = sizes(dry)
    water, holes = sizes(~dry)
    small = masses <= 100000
    # North-south neighbours have constant separation, including at high latitude.
    pairs = (z[1:] > 0) & (z[:-1] > 0)
    w = np.broadcast_to(np.sin(np.pi*np.arange(1, n)/n)[:, None], pairs.shape)
    step = np.average(abs(np.diff(z, axis=0))[pairs], weights=w[pairs]) if pairs.any() else None
    bands = np.bincount(np.searchsorted([200, 500, 1000, 2000, 4000], v[dry]),
                        weights=a[dry], minlength=6)
    return dict(land_pct=100*land/a.sum(), median_m=wmedian(v[dry], a[dry]),
                above_1km_pct_land=100*a[v > 1000].sum()/land, bands_pct_land=(100*bands/land).tolist(),
                dry_step_m=step, dry_pair_pct=100*w[pairs].sum()/w.sum(),
                single_islands=islands, single_holes=holes, small_islands=int(small.sum()),
                small_pct_land=100*masses[small].sum()/land, enclosed=len(water)-1,
                enclosed_km2=water.sum()-water.max())


def readings(z):
    filled, _ = marine_surface(z.ravel(), grid(len(z)))
    return dict(raw=terrain(z), marine=terrain(filled.reshape(z.shape)))


def main():
    """Add first and last saved maps to routine reviews without running another world."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    parser.add_argument('--json', type=Path, required=True)
    args = parser.parse_args()
    results = {}
    graph = CubeSphere(217)
    index = equirect_nodes(graph, 720)
    for arm in expand_arms([args.sweep]):
        runs = results[Path(arm).name] = {}
        for folder in sorted(Path(arm).glob('seed*')):
            snaps = {float(p.stem[1:]): p for p in (folder/'snapshots').glob('t*.npz')
                     if not p.stem.endswith('-plates')}
            if not snaps:
                raise ValueError(f'No snapshots in {folder}')
            run = runs[folder.name] = {}
            for t in sorted({min(snaps), max(snaps)}):
                with np.load(snaps[t]) as d:
                    z = d['elevation_m']
                    if z.size != graph.size:
                        raise ValueError('The atlas review requires grid 217')
                    frame = run[str(t)] = readings(reduce_grid(z[index], 4))
                print(Path(arm).name, folder.name, t, frame['raw'])
    args.json.write_text(json.dumps(results, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
