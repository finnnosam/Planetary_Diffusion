"""Geography of the land against Earth on the same grid: the target measures of STATE (moved here from
outputs/planet-calibration/precheck-p107-transfer/geography.py on 26 Nov, journal 149; the definitions are pass 107's,
journal 144, from the shoreline trace's class Geo).

  python -m planet_reviews.geography <arm folder> [<arm folder> ...] [--window 40] [--json out.json]
  python -m planet_reviews.geography <sweep folder> --control <arm name> [--json out.json]

Given a sweep folder, every arm in it is read (the arms are its sub-folders holding seed* folders), the control first.

Per arm and seed: the 0 Myr snapshot and the mean over the saved snapshots -window ... 0 Myr. Measures (eight-neighbour
graph of the n = 217 cube; elevation relative to sea level):
  land          land share of the globe
  holes         one-cell water holes (a water node whose eight neighbours are land), per globe
  islands       one-cell islands, per globe
  crossings     unique land-water edges (the graph's axis edges) per Mkm^2
  dry4          land whose four-ring ball is all land, % of land
  lowflat4      that dry land with centre < 500 m and four-ring relief < 300 m, % of all land
  low200        land below 200 m, % of land
  far300        land >= 300 km from water (graph distance to the nearest water node next to land), % of land
  low_far300    land below 200 m among that far land, %
  far300_sea    land >= 300 km from the main water body (the largest connected water by area; inland depressions do
                not make a coast), % of land
  low_far300_sea  land below 200 m among that far land, %
  shelf200      water 0-200 m deep, % of the water area
  coast_step    median height jump across a land-water axis edge, m (edges weighted by their estimated shared face,
                sqrt(a_i a_j) / d_ij)
  small_islands  % of land on connected land masses smaller than 100,000 km² (including one-cell islands)
  largest_low    largest connected area of land below 200 m, million km²
  high2, high4   % of land at or above 2,000 and 4,000 m
  largest_high2, largest_high4  largest connected area above each inclusive threshold, million km²
(The measures far300_sea through coast_step added 27 Nov, journal 151, from the independent review of 27 Nov: interiors.py and spatial.py in
outputs/review-astra/2026-11-27/. Read far300 and far300_sea side by side: the difference does not say which
depressions should be lakes, dry basins or shallow seas, and the sea solve counts every node below the level.)
The first arm is the reference of the paired differences (per seed, then the mean and sd over seeds). Earth: ETOPO on
the same grid (outputs/planet-reference/earth-n217.npz) with the ice regions (planet_earth.reference.ice_mask) left out
of every count and area (dry4 also needs its ball outside them). Earth's far-land numbers use the graph distance like
the planet's (the review's 3.8 / 19.2% used another distance and are not comparable).

The marine-water reading (added 28 Nov, journal 170; the user's decision on the third review's proposal, journals
168-169, Astra's probe p12): every measure again on a surface where each inland closed depression whose spill point
stands above sea level reads at its spill level, as land ("distance to marine water"; a spill level marks where a basin
would overflow, not that it holds a lake). Water is then only what connects, below sea level, to the deep ocean (nodes
below -1,500 m; with none, the largest water body). Applied to Earth and the planet alike and printed beside the raw
reading, never in place of it; earlier results keep their raw definition.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from planet_grid.jit import njit
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.graphops import components

KEYS = ('land', 'holes', 'islands', 'crossings', 'dry4', 'lowflat4', 'low200', 'far300', 'low_far300',
        'far300_sea', 'low_far300_sea', 'shelf200', 'coast_step', 'small_islands', 'largest_low',
        'high2', 'largest_high2', 'high4', 'largest_high4')


MARINE_SEED_M = -1500.   # the deep ocean that seeds the marine water (Astra's p12)


def marine_surface(z, g):
    """The marine-water reading's surface: inland closed depressions that spill above sea level filled to their spill
    level (priority flood from the water connected to the deep ocean). Only nodes at or below sea level change; each
    takes the spill level of its whole enclosing closed basin, which in a rimmed interior can stand above the land
    around the pit (Astra's p12 definition). Returns (surface, filled-node mask)."""
    z = np.asarray(z, np.float64)
    seed = z < MARINE_SEED_M
    if not seed.any():                                   # no deep ocean: the largest water body seeds it
        water = z <= 0
        if not water.any():
            return z.copy(), np.zeros(z.size, bool)
        lab = components(water, g.nbr)
        seed = lab == np.bincount(lab[water], weights=g.area[water]).argmax()
    ocean = gl.connected_ocean(z, seed, g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(z.size, bool), g.nbr, 0.))
    lake = ~ocean & (z <= 0) & (zf > 0)
    return np.where(lake, zf, z), lake


def wmedian(v, w):
    """Weighted median (the first value whose cumulative weight reaches half; the review's quant)."""
    if v.size == 0:
        return float('nan')
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return float(v[o][np.searchsorted(c, 0.5*c[-1])])


def connected_land(z, land, g):
    """Component areas in million km² on the valid land mask. Masked cells cannot join two regions."""
    def areas(mask):
        labels = components(mask, g.nbr)
        return np.bincount(labels[mask], weights=g.area[mask])/1e12

    masses = areas(land)
    total = masses.sum()

    def percent(area):
        return 100.*area/total if total else 0.

    out = {'small_islands': percent(masses[masses < .1].sum()),
           'largest_low': areas(land & (z < 200.)).max(initial=0.)}
    for km in (2, 4):
        high = areas(land & (z >= km*1000.))
        out[f'high{km}'] = percent(high.sum())
        out[f'largest_high{km}'] = high.max(initial=0.)
    return out


@njit(cache=True)
def _ring_extrema(z, valid, nb, rings):
    """Propagate min, max and validity together without materializing three N by 8 arrays per ring."""
    lo, hi, ok = z.copy(), z.copy(), valid.copy()
    next_lo, next_hi, next_ok = np.empty_like(lo), np.empty_like(hi), np.empty_like(ok)
    for _ in range(rings):
        for i in range(z.size):
            a, b, v = lo[i], hi[i], ok[i]
            for j in nb[i]:
                a, b, v = min(a, lo[j]), max(b, hi[j]), v and ok[j]
            next_lo[i], next_hi[i], next_ok[i] = a, b, v
        lo, next_lo = next_lo, lo
        hi, next_hi = next_hi, hi
        ok, next_ok = next_ok, ok
    return lo, hi, ok


class Geo:
    def __init__(self, g, valid=None):
        self.g = g
        nbr = g.nbr.copy()
        bad = nbr < 0
        nbr[bad] = np.broadcast_to(np.arange(g.size)[:, None], nbr.shape)[bad]
        self.nb = nbr
        i, k = np.where(g.axis & (np.arange(g.size)[:, None] < np.where(bad, -1, g.nbr)))
        self.ei, self.ej = i, g.nbr[i, k]
        self.ew = np.sqrt(g.area[self.ei]*g.area[self.ej])/g.dist[i, k]
        self.valid = np.ones(g.size, bool) if valid is None else valid
        self.A = g.area[self.valid].sum()

    def measures(self, z):
        g, a, nb, v = self.g, self.g.area, self.nb, self.valid
        land = z > 0
        hole = ~land & land[nb].all(1) & v
        island = land & (~land[nb]).all(1) & v
        L = land & v
        aland = a[L].sum()
        low, high, ok = _ring_extrema(z, v, nb, 4)
        dry4 = L & ok & (low > 0)
        lowflat = dry4 & (high-low < 300.) & (z < 500.)
        coast_w = ~land & land[nb].any(1)
        d = gl.distance_to(coast_w, g.nbr, g.dist, 301e3)
        far = L & (d >= 300e3)
        lab = components(~land, g.nbr)
        sea = np.zeros(g.size, bool)
        if (~land).any():
            sea = lab == np.bincount(lab[~land], weights=a[~land]).argmax()
        d_sea = gl.distance_to(coast_w & sea, g.nbr, g.dist, 301e3)
        far_sea = L & (d_sea >= 300e3)
        W = ~land & v
        ev = v[self.ei] & v[self.ej]
        cross = (land[self.ei] != land[self.ej]) & ev
        return {'land': float(aland/self.A), 'holes': int(hole.sum()), 'islands': int(island.sum()),
                'crossings': float(cross.sum()/(self.A/1e12)),
                'dry4': 100*float(a[dry4].sum()/aland), 'lowflat4': 100*float(a[lowflat].sum()/aland),
                'low200': 100*float(a[L & (z < 200.)].sum()/aland), 'far300': 100*float(a[far].sum()/aland),
                'low_far300': 100*float(a[far & (z < 200.)].sum()/max(a[far].sum(), 1.)),
                'far300_sea': 100*float(a[far_sea].sum()/aland),
                'low_far300_sea': 100*float(a[far_sea & (z < 200.)].sum()/max(a[far_sea].sum(), 1.)),
                'shelf200': 100*float(a[W & (z >= -200.)].sum()/max(a[W].sum(), 1.)),
                'coast_step': wmedian(np.abs(z[self.ei[cross]]-z[self.ej[cross]]), self.ew[cross]),
                **connected_land(z, L, g)}


def seed_read(geo, sd, window):
    snaps = sorted((sd/'snapshots').glob('t*.npz'))
    tags = {}
    for f in snaps:
        name = f.name
        if name.endswith('-plates.npz'):
            continue
        t = float(name[1:].split('.npz')[0])
        if -window-1e-6 <= t <= 1e-6:
            tags[t] = f
    if 0.0 not in tags:
        return None
    zs = {t: np.load(f)['elevation_m'].astype(np.float64) for t, f in sorted(tags.items())}
    out = {'n_window': len(zs)}
    for suffix, surf in (('', lambda z: z), ('_marine', lambda z: marine_surface(z, geo.g)[0])):
        by_time = {t: geo.measures(surf(z)) for t, z in zs.items()}
        win = by_time.values()
        out['end'+suffix] = by_time[0.]
        out['window'+suffix] = {k: float(np.mean([w[k] for w in win])) for k in KEYS}
    return out


def fmt(v, k):
    return f'{v:.0f}' if k in ('holes', 'islands', 'coast_step') else (f'{v:.4f}' if k == 'land' else f'{v:.2f}')


def expand_arms(paths, control=None):
    """Arm folders from the paths given: an arm (it holds seed* folders) stays; a sweep folder becomes its arms, the
    control first."""
    arms = []
    for p in map(Path, paths):
        if any(p.glob('seed*')):
            arms.append(p)
            continue
        sub = sorted(d for d in p.iterdir() if d.is_dir() and any(d.glob('seed*')))
        if control is not None:
            sub.sort(key=lambda d: d.name != control)
        arms.extend(sub)
    if not arms:
        raise SystemExit(f'no arm folders (with seed* inside) in {paths}')
    return [str(x) for x in arms]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('arms', nargs='+')
    ap.add_argument('--window', type=float, default=40.)
    ap.add_argument('--json', default=None)
    ap.add_argument('--control', default=None, help='with a sweep folder: the arm read first')
    a = ap.parse_args(argv)
    a.arms = expand_arms(a.arms, a.control)
    g = CubeSphere(217)
    geo = Geo(g)
    out = {}
    earth_f = OUTPUTS/'planet-reference'/'earth-n217.npz'
    if earth_f.exists():
        from planet_earth.reference import ice_mask
        ez = np.load(earth_f)['elevation_m'].astype(np.float64)
        eg = Geo(g, ~ice_mask(g))
        out['earth'] = eg.measures(ez)
        out['earth_marine'] = eg.measures(marine_surface(ez, g)[0])
    for arm in a.arms:
        arm = Path(arm)
        out[arm.name] = {sd.name: r for sd in sorted(arm.glob('seed*')) if (r := seed_read(geo, sd, a.window))}
    names = [Path(x).name for x in a.arms]
    for sfx, title in (('', 'raw (every node below sea level is water)'),
                       ('_marine', 'marine-water reading (inland depressions spilling above sea level read at their spill level)')):
        print(f'Geography (STATE 4a; trace definitions), {title}. Window: saved snapshots -{a.window:.0f} ... 0 Myr.')
        print('measure | ' + ' | '.join(f'{n}: 0 Myr; window' for n in names) + ' | Earth')
        for k in KEYS:
            row = []
            for n in names:
                S = out[n].values()
                row.append(f"{fmt(np.mean([s['end'+sfx][k] for s in S]), k)}; "
                           f"{fmt(np.mean([s['window'+sfx][k] for s in S]), k)}")
            e = fmt(out['earth'+sfx][k], k) if 'earth'+sfx in out else '-'
            print(f'{k} | ' + ' | '.join(row) + f' | {e}')
        ref = names[0]
        for n in names[1:]:
            common = sorted(set(out[ref]) & set(out[n]))
            print(f'\npaired {n} minus {ref}, {title}, over seeds {", ".join(s[4:] for s in common)}: '
                  'mean (sd) at 0 Myr; window')
            for k in KEYS:
                de = [out[n][s]['end'+sfx][k]-out[ref][s]['end'+sfx][k] for s in common]
                dw = [out[n][s]['window'+sfx][k]-out[ref][s]['window'+sfx][k] for s in common]
                print(f'{k} | {np.mean(de):+.4g} ({np.std(de):.3g}); {np.mean(dw):+.4g} ({np.std(dw):.3g}) | per seed window: '
                      + ' '.join(f'{x:+.3g}' for x in dw))
        print()
    for n in names:
        for sfx, title in (('', 'raw'), ('_marine', 'marine-water reading')):
            print(f'\nper seed, {n}, {title} (0 Myr; window):')
            for s, r in out[n].items():
                print(f'{s} | ' + ' | '.join(f"{k} {fmt(r['end'+sfx][k], k)}; {fmt(r['window'+sfx][k], k)}" for k in KEYS))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
