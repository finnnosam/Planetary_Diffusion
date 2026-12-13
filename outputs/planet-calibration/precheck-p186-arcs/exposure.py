"""Read exposure on the fixed pass 184 cells before running any new thickness inversion."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from belts import OUT, ROOT
from forward import shift
from predict import OUT as MODERN, REF
from score import matches


def exact():
    with np.load(MODERN/'predictions.npz') as old:
        z = old['z']
        land = old['land']
        for name in ('random', 'zero', 'ocean'):
            land &= abs(old[name+'_elevation']-z) <= 10
        return land


def highlands(g, z, metrics):
    with np.load(REF/'moho-independent-n217.npz') as obs:
        groups = dict(matches(g, dict(z=z, land=exact(), **metrics), obs, list(metrics)))
    for name in ('usgs_na', 'sam_pts'):
        group = groups[name]
        keep = (group['z'] > 2250) & (group['z'] <= 2750)
        print(name, keep.sum(), 'matched highland cells')
        for k in metrics:
            m = group[k][keep]
            print(k, 'weighted mean', round(np.average(m, weights=group['weight'][keep]), 4),
                  'cells with any', (m > 0).sum())


def load_history(g):
    with np.load(ROOT/'thermal.npz') as old:
        c, land, z = old['cont'], old['land'], old['z']
    ix = np.flatnonzero(c)
    all_belts = []
    for start in range(0, 250, 10):
        with np.load(OUT/f'belt-{start:03d}.npz') as data:
            np.testing.assert_array_equal(ix, data['ix'])
            all_belts.append(data['belt'])
    belt = np.concatenate(all_belts)
    reset = belt.copy()
    for start in range(0, 250, 10):
        with np.load(ROOT/f'history-{start:03d}.npz') as data:
            reset[start:start+10] &= data['change'] <= 1e-10
    return c, land, z, belt, reset


def world(c, array):
    result = np.zeros(len(c), float)
    result[c] = array
    return result


def main():
    g = CubeSphere(217)
    c, land, z, belt, reset = load_history(g)
    measures = dict(ever=belt.any(0), reset=reset.any(0), recent=reset[:66].any(0),
                    belt_myr=belt.sum(0), reset_myr=reset.sum(0))
    fields = {k: world(c, v) for k, v in measures.items()}
    for k, v in fields.items():
        print(k, 'global scored land', np.average(v[land], weights=g.area[land]))
    highlands(g, z, fields)
    np.savez_compressed(OUT/'events.npz', c=c, belt=belt, reset=reset, perm=shift(g.xyz[c]))


if __name__ == '__main__':
    main()
