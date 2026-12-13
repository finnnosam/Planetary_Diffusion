"""Spatial sensitivity of the western result and relationship to younger rocks."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from assess import local_bootstrap
from belts import OUT, ROOT
from exposure import exact
from predict import REF
from score import matches


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as f:
        z, land, c = f['z'], f['land'], f['cont']
    with np.load(OUT/'slab-events.npz') as f, np.load(OUT/'dated-events.npz') as rocks:
        mask = land & f['region']
        actual = f['reset'].any(0)
        shifted = actual[f['perm']]
        after = rocks['isotope'][:48].any(0)
        print('Western nodes, sampled all ages / strict', mask.sum(),
              rocks['reset'][:, mask[c]].any(0).sum(), rocks['isotope'][:, mask[c]].any(0).sum())
        print('Younger dates in western land', after[mask[c]].sum())
        for name, sel in [('footprint', actual), ('shifted', shifted), ('outside', mask[c] & ~actual)]:
            print(name, sel.sum(), after[sel].sum(), 'area fraction with dates',
                  round(np.average(after[sel], weights=g.area[c][sel]), 4))
    arms = ['arc', 'slab', 'slab-shift']
    data = {}
    for arm in arms:
        with np.load(OUT/f'{arm}.npz') as f:
            data[arm] = f['crust']
    with np.load(REF/'moho-independent-n217.npz') as obs:
        group = next(matches(g, dict(z=z, land=mask, **data), obs, arms))[1]
        high = next(matches(g, dict(z=z, land=exact()), obs, []))[1]
    remove = high['cell'][(high['z'] > 2250) & (high['z'] <= 2750)]
    for baseline in ('arc', 'slab-shift'):
        print('Versus', baseline)
        row, col = np.divmod(group['cell'], 360)
        for stride in (5, 10):
            for north in (0, stride/2):
                for east in (0, stride/2):
                    block = ((row+.5+north)//stride)*100+(col+.5+east)//stride
                    result = local_bootstrap(dict(group, block=block), 'slab', baseline)
                    print(stride, north, east, result['tiles'], np.round(result['interval'], 3))
        diff = abs(group['slab']-group['h'])-abs(group[baseline]-group['h'])
        changes = []
        for tile in np.unique(group['block']):
            retain = group['block'] != tile
            changes.append(np.average(diff[retain], weights=group['weight'][retain]))
        print('Omit any original tile', np.round([min(changes), max(changes)], 3))
        keep = ~np.isin(group['cell'], remove)
        print('Without highlands', keep.sum(), local_bootstrap(
            {k: v[keep] for k, v in group.items()}, 'slab', baseline))


if __name__ == '__main__':
    main()
