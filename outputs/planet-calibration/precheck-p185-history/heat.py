"""Heat-flow sampling and independent checks on the matched highland comparison."""
import numpy as np

from planet_earth.crust1 import crust1_cell
from planet_earth.heat_flow import cell_medians
from planet_grid.sphere_graph import CubeSphere
from measure import ROOT, REF, OUT, maps, matches, rank


def main():
    g = CubeSphere(217)
    heat, count = cell_medians()
    with np.load(ROOT/'thermal.npz') as f, np.load(ROOT/'mean-placed.npz') as mean:
        land = f['land']
        d = dict(z=f['z'], land=land.copy(), placed=f['placed'], cooling=f['cooling'],
                 zero=f['zero'], shifted=f['shifted'], averaged=mean['thermal'], **dict(maps(g)))
    fields = list(d)[2:]
    ix = crust1_cell(g)[land]
    area = np.bincount(ix, g.area[land], minlength=64800)
    full = (area > 0) & (count >= 3)
    print('Heat cells with >= 3 parents', full.sum())
    for k in fields:
        a = np.bincount(ix, g.area[land]*d[k][land], minlength=64800)
        print(k, 'r', round(np.corrcoef(rank(a[full]/area[full]), rank(heat[full]))[0, 1], 3))
    with np.load(OUT/'predictions.npz') as old:
        for arm in ('random', 'zero', 'ocean'):
            d['land'] &= abs(old[arm+'_elevation']-d['z']) <= 10
    with np.load(REF/'moho-independent-n217.npz') as obs:
        high = dict(matches(g, d, obs, fields))
    print(fields)
    for name in ('usgs_na', 'sam_pts'):
        data = high[name]
        for lo, hi in [(2250, 2500), (2500, 2750), (2250, 2750)]:
            m = (data['z'] > lo) & (data['z'] <= hi)
            q = heat[data['cell'][m]]
            print(name, lo, hi, 'cell count', m.sum(), 'heat cells', np.isfinite(q).sum(),
                  'median', np.nanmedian(q) if np.isfinite(q).any() else None)
            print(np.round([np.average(data[k][m], weights=data['weight'][m]) for k in fields], 1))


if __name__ == '__main__':
    main()
