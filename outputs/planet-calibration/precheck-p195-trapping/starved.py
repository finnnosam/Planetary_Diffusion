"""Run with no arguments on the pass 192 legacy solver. Add --test on the coupled solver."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_landscape import graph_landscape as gl
from scripts.preview_surface import replay

ARM = OUTPUTS/'planet-calibration/sweep-20261212-212628/lake_fill_rule-exact'


def example(phi, factor, test):
    cap = gl.column_solid(1000., phi, .00039)
    supply = factor*cap
    z = np.array([-1., 1000., 0., 1000.+2*supply])
    one = np.ones(4)
    ph = np.array([0., 0., phi, 0.])
    a = (z, np.maximum(z, [-1., 1000., 1000., 0.]), z < 0., np.array([0, 0, 1, 2]), one, np.arange(4),
         np.array([4., 3., 2., 1.]), one, 0., 1., 10000., 1., one, .1, 6, 0., one*0., one*0.,
         ph, one*.00039, 1./(1-ph), True)
    expected = (1000.+max(0., supply-cap)/3)/2
    result = gl.erode_and_deposit_column(*a, True) if test else gl.erode_and_deposit_column(*a)
    print(phi, factor, 'expected actual', expected, result[0][1])
    if test:
        assert abs(result[0][1]-expected) < 1e-6


def check(args, result, control=None):
    z, zf, ocean, rec, dist, stack, area, K, m, _, Sc, dt, cell, tol, _, theta, cover = args[:17]
    zn, _, _, sea, solid = result
    q = gl.accumulate(rec, stack, -solid*cell)
    moved = np.abs(solid*cell).sum()
    assert abs((solid*cell).sum()+sea.sum()) < moved*1e-10
    assert np.abs(q[ocean]-sea[ocean]).sum() < moved*1e-10
    lake = (zf-z) > tol
    storage = np.bincount(rec, weights=lake*solid*cell, minlength=len(z))
    other = np.bincount(rec[~lake], minlength=len(z))
    incoming = q+solid*cell
    # All upstream neighbours are lakes. Positive stored volume, negligible flux past them.
    mask = ~ocean & ~lake & (other == 0) & (storage > 1.) & (np.abs(incoming) < 1.)
    i = np.flatnonzero(mask) if control is None else control[0]
    j = rec[i]
    base = np.where(ocean[j], 0., np.where(lake[j], zf[j], zn[j]))
    # Evaluate the analytical zero-flux update at the same downstream base.
    f = K[i]*area[i]**m*dt/dist[i]
    v = (z[i]+f*base+K[i]*dt*theta)/(1.+f)
    if theta > 0.:
        v = np.where(area[i]**m*(v-base)/dist[i] <= theta, z[i], v)
        v0 = (z[i]+f*base)/(1.+f)
        v = np.where(cover[i] > 0., np.minimum(v, np.maximum(v0, z[i]-cover[i])), v)
    v = np.minimum(np.minimum(v, base+Sc*dist[i]), z[i])
    err = np.abs(np.minimum(zn[i], z[i])-v)
    fixed = ocean[j] | lake[j]
    if control is not None:
        for k in np.flatnonzero(~mask[i]):
            # Preserve the zero-supply comparison and check the new supply separately.
            u = i[k]
            dep = args[9]*max(0., incoming[u])*args[20][u]/area[u]
            cut = (z[u]+dep+f[k]*base[k]+K[u]*dt*theta)/(1.+f[k])
            if theta > 0. and area[u]**m*(cut-base[k])/dist[u] <= theta:
                cut = z[u]+dep
            if theta > 0. and cover[u] > 0.:
                cut = min(cut, max((z[u]+dep+f[k]*base[k])/(1.+f[k]), z[u]-cover[u]))
            actual = min(z[u], base[k]+Sc*dist[u], cut)
            print('changed node / incoming m3 / stored m3 / discrepancy m assuming zero and measured',
                  u, incoming[u], storage[u], err[k], abs(min(z[u], zn[u])-actual))
    return (i, err), np.array([len(i), (err > .001).sum(), (err[fixed] > .001).sum(),
                               err.sum(), err.max(initial=0.), -np.minimum(solid, 0.)@cell/1e9, sea.sum()/1e9])


def main(test):
    for phi in [0., .56]:
        for factor in [0., .5, 1., 2.]:
            example(phi, factor, test)
    kernel = gl.erode_and_deposit_column

    def capture(*a):
        # Same old substep inputs even when evaluating the corrected equation.
        original = kernel(*a)
        for iterations in [6, 18]:
            args = (*a[:14], iterations, *a[15:])
            start = original if iterations == 6 else kernel(*args)
            control, row = check(args, start)
            results[iterations, 'old'].append(row)
            if test:
                variant = kernel(*args[:22], True)
                _, alt = check(args, variant, control)
                results[iterations, 'new'].append(alt)
        return original

    print('seed iterations arm eligible above_mm fixed_base_above_mm sum_m max_m total_erosion_km3 ocean_km3')
    with patch.object(gl, 'erode_and_deposit_column', capture):
        for seed in range(1001, 1007):
            results = {(n, arm): [] for n in [6, 18] for arm in (['old', 'new'] if test else ['old'])}
            replay(seed, ARM, [], True)
            for (n, arm), rows in results.items():
                assert len(rows) == 4
                total = np.sum(rows, axis=0)
                total[4] = np.max(rows, axis=0)[4]
                print(seed, n, arm, *total.round(8), flush=True)
                if arm == 'new':
                    assert total[3] <= .05*np.sum(results[n, 'old'], axis=0)[3]


if __name__ == '__main__':
    main('--test' in sys.argv)
