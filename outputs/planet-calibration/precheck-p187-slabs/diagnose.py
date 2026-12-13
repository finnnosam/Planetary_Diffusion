"""Separate cross-margin and along-margin errors after the primary test."""
import numpy as np

from paths import ARCS, ROOT, OUT, regions
from exposure import highlands
from rocks import timing
from evaluate import reference, scores
from trench import predict


def main():
    g, c, ix, us, _ = regions()
    lat = np.floor(np.degrees(np.arcsin(g.xyz[ix, 2])))
    area = g.area[ix]/1e12
    with np.load(OUT/'reference.npz') as f, np.load(OUT/'past.npz') as m:
        ref = dict(f)
        pred, _ = predict(*(m[k] for k in ['distance', 'side', 'normal', 'retreat', 'incoming']))
        belt = m['belt']
    fields = {k: np.zeros(len(c)) for k in ('reference', 'bend', 'arc')}
    for names, region in [(['Laramide'], us), (['Southern', 'Peruvian', 'Colombian', 'Puna', 'Altiplano'], ~us)]:
        target, valid, pairs = reference(ref, names)
        rows = np.array([np.isin(lat, lat[v]) for v in target])
        for name, mask in [('reference', target), ('bend', pred), ('arc', belt)]:
            b = mask & valid[:, None] & region
            fields[name][ix[region]] = b[:, region].any(0)
            if name == 'reference':
                continue
            print(name, 'excess outside mapped rows', (area*(b & ~rows)).sum()/(area*(b & ~target)).sum(),
                  'restricted IoU', scores(target, b & rows, target & b, area)['iou'])
            for slab in names:
                a = ref[slab]
                print(slab, 'recall', (area*(b & a)).sum()/(area*a).sum())
        exits = target[1:] & ~target[:-1] & pairs[:, None]
        edge = np.minimum.reduce([np.nan_to_num(ref['edge_'+s][:-1], nan=np.inf) for s in names])
        assert np.isfinite(edge[exits]).all()
        print('Exits, >=46 km from remaining outline', exits.sum(), (edge[exits] >= 46.).sum())
    with np.load(ROOT/'thermal.npz') as data:
        highlands(g, data['z'], fields)
    with np.load(ARCS/'events.npz') as old, np.load(OUT/'events.npz') as new:
        with np.load(ARCS/'dated-events.npz') as rocks:
            times, nodes = np.where(rocks['isotope'])
            timing(nodes, times, new['belt'], rocks['perm'])
        diff = old['reset'] != new['reset']
        print('Reset changes, columns and last reset changes', diff.sum(), diff.any(0).sum(),
              (np.argmax(np.vstack([old['reset'], np.ones(c.sum(), bool)]), axis=0) !=
               np.argmax(np.vstack([new['reset'], np.ones(c.sum(), bool)]), axis=0)).sum())
    for arm in ('arc', 'slab', 'slab-shift'):
        with np.load(ARCS/f'{arm}.npz') as old, np.load(OUT/f'{arm}.npz') as new:
            print(arm, 'changed thermal columns, max crust delta km',
                  np.count_nonzero(old['thermal'][c] != new['thermal'][c]),
                  np.max(abs(old['crust']-new['crust'])))


if __name__ == '__main__':
    main()
