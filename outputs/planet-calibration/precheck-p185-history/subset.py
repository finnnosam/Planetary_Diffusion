"""Report how much of the result remains away from extreme cells."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.lithosphere import thickness_km
from planet_tectonics.params import PARAMS
from measure import ROOT, REF, maps, matches, paired, ARMS


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as f:
        data = dict(f)
    depth = dict(maps(g))
    crust = {}
    for arm in ARMS:
        with np.load(ROOT/f'{arm}.npz') as f:
            crust[arm] = f['crust']
    land = data['land']
    regular = land & (data['gaps'] == 0) & (abs(data['net']) <= np.log(3.))
    lo, hi = thickness_km(np.array([0., 3600.]), PARAMS)
    inside = regular & np.all([(v >= lo) & (v <= hi) for v in depth.values()], axis=0)
    for mask in (regular, inside):
        a = g.area[mask]
        print('Share of land', a.sum()/g.area[land].sum())
        for source, v in depth.items():
            print(source, np.round([np.average(abs(v[mask]-data[k][mask]), weights=a) for k in ARMS], 2))
        with np.load(REF/'moho-independent-n217.npz') as obs:
            cells = dict(matches(g, dict(land=mask, z=data['z'], **crust), obs, ARMS))
        for k in ('cooling', 'shifted'):
            print(k, paired(cells, 'placed', k))


if __name__ == '__main__':
    main()
