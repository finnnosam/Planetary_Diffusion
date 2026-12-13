"""Exact fixed-relief shoreline bounds and spatial budgets, for raw and marine readings."""
import heapq
import json
import numpy as np
from planet_grid.jit import njit
from planet_grid.sphere_graph import CubeSphere
from planet_earth.reference import ice_mask
from planet_reviews.geography import marine_surface, wmedian, MARINE_SEED_M
from planet_reviews.atlas_terrain import grid, terrain
from planet_landscape.graph_landscape import distance_to
from scripts.earth_history import equirect_nodes, reduce_grid, read_earth
from recover import REF, OUT, AGES
from modern import earth


@njit(cache=True)
def flood_levels(z, nbr, seed_depth):
    """First waterline at which a cell connects to any sufficiently deep ocean seed."""
    cost = z+seed_depth
    heap = [(cost[i], i) for i in range(len(z))]
    heapq.heapify(heap)
    while heap:
        h, i = heapq.heappop(heap)
        if h > cost[i]:
            continue
        for j in nbr[i]:
            if j >= 0:
                level = max(h, z[j])
                if level < cost[j]:
                    cost[j] = level
                    heapq.heappush(heap, (level, j))
    return cost


def lines(levels, dry, area):
    """Scan every distinct dry mask. Use open intervals to avoid ties at saddle heights."""
    idx = np.argsort(levels)
    h, a, land = levels[idx], area[idx], dry[idx]
    end = np.flatnonzero(h[1:] != h[:-1])
    shifts = (h[end]+h[end+1])/2
    ref = a[land].sum()
    exposed = a.sum()-np.cumsum(a)[end]
    wrong = a[~land].sum()+np.cumsum(np.where(land, a, -a))[end]
    return dict(actual=0., matched=float(shifts[np.argmin(abs(exposed-ref))]),
                best=float(shifts[np.argmin(wrong)]))


def regions(g, c):
    inside = c & (distance_to(~c, g.nbr, g.dist, 301e3) >= 300e3)
    return dict(interior=inside, margin=c & ~inside, ocean=~c)


def reading(z, g, marine):
    return marine_surface(z, g)[0] if marine else z


def budget(z, ref, a, areas):
    missed = (z <= 0) & (ref > 0)
    extra = (z > 0) & (ref <= 0)
    dry = z > 0
    def pct(mask, factor=1.):
        return float(100*(a*factor)[mask].sum()/a.sum())
    def part(weights):
        return dict(missed=pct(missed, weights), deep=pct(missed & (z < -500), weights),
                    extra=pct(extra, weights), deficit=pct(missed, weights)-pct(extra, weights))
    result = dict(land=pct(dry), median=wmedian(z[dry], a[dry]),
                  high=100*pct(z > 1000)/pct(dry), low=100*pct(dry & (z <= 200))/pct(dry),
                  wrong=pct(missed | extra), **part(1.))
    result['areas'] = {k: part(v) for k, v in areas.items()}
    np.testing.assert_allclose(sum(result['areas'][k]['deficit'] for k in ('interior','margin','ocean')),
                               result['deficit'], atol=1e-9)
    return result


def compare(g, z, ref, weights, parts, native, cell_area, marine):
    target = reading(ref, g, marine)
    levels = flood_levels(z, g.nbr, -MARINE_SEED_M) if marine else z
    shifts = lines(levels, target > 0, weights)
    result = dict(reference=budget(target, target, weights, parts))
    for key, level in shifts.items():
        v = reading(z-level, g, marine)
        if marine:
            assert (z-level < MARINE_SEED_M).any()
            np.testing.assert_array_equal(v > 0, levels > level)
        r = budget(v, target, weights, parts)
        vol = (np.maximum(level-native, 0)-np.maximum(-native, 0))@cell_area/1e9
        r.update(shift_m=level, water_delta_km3=float(vol))
        if len(v) == 180*360:
            r['terrain'] = terrain(v.reshape(180, 360))
        result[key] = r
    assert result['best']['wrong'] <= result['actual']['wrong']+1e-8
    assert abs(result['matched']['deficit']) <= abs(result['actual']['deficit'])+1e-8
    return result


def main():
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    atlas = grid(180)
    history = {}
    for t in AGES:
        with np.load(REF/f'{t}.npz') as f:
            h = f['elevation_m'].astype(float)
            masks = regions(g, f['continental'])
            z = f['z'].ravel()
            np.testing.assert_array_equal(z, reduce_grid(h[idx], 4).ravel())
        parts = {k: reduce_grid(m[idx], 4).ravel() for k, m in masks.items()}
        ref = read_earth(t).astype(float).ravel()
        history[t] = {mode: compare(atlas, z, ref, atlas.area, parts, h, g.area, mode == 'marine')
                      for mode in ('raw', 'marine')}
    etopo, continent, _ = earth(g)
    both = masks['interior'] & regions(g, continent)['interior']
    masks['common'] = both
    weights = g.area*(~ice_mask(g))
    modern = {mode: compare(g, h, etopo.astype(float), weights, masks, h, g.area, mode == 'marine')
              for mode in ('raw', 'marine')}
    (OUT/'shore.json').write_text(json.dumps(dict(dates=history, modern=modern), indent=2, allow_nan=False))
    report(history, modern)


def report(history, modern):
    for label, data in [('history', list(history.values())), ('modern', [modern])]:
        for mode in ('raw','marine'):
            print(label, mode)
            rows = [item[mode] for item in data]
            keys = ['land','median','high','low','missed','extra','deep','wrong','shift_m','water_delta_km3']
            print(*keys, 'median and high errors')
            for name in ('reference','actual','matched','best'):
                v = [np.mean([r[name].get(k, 0.) for r in rows]) for k in keys]
                err = [np.mean([abs(r[name][k]-r['reference'][k]) for r in rows]) for k in ('median','high')]
                print(name,*np.round(v+err, 2))
            for k in rows[0]['actual']['areas']:
                print(k, 'missed extra deep deficit',
                      *np.round([np.mean([r['actual']['areas'][k][m] for r in rows])
                                 for m in ('missed','extra','deep','deficit')], 3))


if __name__ == '__main__':
    main()
