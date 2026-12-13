"""Pass 192. Run from root with PYTHONPATH=. and NUMBA_NUM_THREADS=2."""
from pathlib import Path
from unittest.mock import patch

import numpy as np

from planet_landscape import graph_landscape as gl
from scripts.preview_surface import CubeSphere, replay


def source_lake_outlet(exact):
    z = np.array([-1., 0., 3000.])
    one = np.ones(3)
    phi = np.array([0., .56, 0.])
    c = one*.00039
    zn, _, _, sea, solid = gl.erode_and_deposit_column(
        z, np.array([-1., 1000., 3000.]), z < 0., np.array([0, 0, 1]), one, np.arange(3),
        one, one, 0., 0., 5000., 1., one, .1, 6, 0., one*0., one*0., phi, c, 1/(1-phi), exact)
    print('1000 m supply: reported, booked bulk, booked solid, required solid, excess',
          zn[1], gl.column_bulk(solid[1], phi[1], c[1]), solid[1], gl.column_solid(1000., phi[1], c[1]), sea[0])


def check(g, a, result):
    z, zf, ocean, rec, _, stack = a[:6]
    area, tol = a[12:14]
    h, phi, c = a[17:20]
    zn, _, _, sea, ds = result
    q = gl.accumulate(rec, stack, -ds*area)
    scale = np.abs(ds*area).sum()
    assert abs((ds*area).sum()+sea.sum()) < scale*1e-10
    assert np.abs(q[ocean]-sea[ocean]).sum() < scale*1e-10
    idx = np.flatnonzero(zf-z > tol)
    far = gl.distance_to(ocean, g.nbr, g.dist, 300e3)[idx] >= 300e3
    gaps, early, errors = [], [], []
    for i in idx:
        y = gl.column_solid(h[i], phi[i], c[i])+ds[i]
        actual = z[i]+(gl.column_bulk(y, phi[i], c[i])-h[i])
        free = gl.column_solid(h[i]+(zf[i]-z[i]), phi[i], c[i])-y
        gaps.append(zf[i]-actual)
        early.append(min(max(free, 0.)*area[i], max(0., q[i])))
        errors.append(abs(actual-zn[i]))
    gap = np.array(gaps)
    over = idx[gap < -1e-6]
    assert np.all((h[over] < 0.) & (h[over]+ds[over] > 0.))
    spill = q[idx] > 1.  # ignore sub-cubic-metre roundoff
    fail = spill & (gap > .001)
    totals = []
    for mask in (np.ones_like(far), far):
        totals.extend([mask.sum(), (mask & spill).sum(), (mask & fail).sum(), np.array(early)[mask & fail].sum()/1e9])
    storage = ds[idx]*area[idx]
    volumes = np.array([sea.sum(), storage[far].sum(), storage.sum()])/1e9
    return totals, [gap[spill].max(initial=0.), (-gap).max(initial=0.), max(errors, default=0.)], volumes


def main():
    source_lake_outlet(False)
    source_lake_outlet(True)
    g = CubeSphere(217)
    folder = Path('outputs/planet-calibration/sweep-20261211-174751/water_load_rule-displaced')
    original = gl.erode_and_deposit_column

    def observe(*a):
        result = original(*a)
        row = check(g, a, result)
        if a[21]:
            fixed.append(row)
        else:
            legacy.append(row)
            paired.append(check(g, a, original(*a[:21], True)))
        return result

    print('seed rule | lake spill early km3 | same >=300km inland | max gap at spill, overfill, height error (m)')
    with patch.object(gl, 'erode_and_deposit_column', observe):
        for seed in range(1001, 1007):
            legacy, fixed, paired = [], [], []
            replay(seed, folder, [{'lake_fill_rule': 'exact'}], True)
            volumes = {}
            for label, rows in [('linear', legacy), ('exact', fixed), ('paired', paired)]:
                assert len(rows) == 4
                totals, peaks, vol = zip(*rows)
                peak = np.max(peaks, axis=0)
                print(seed, label, *np.sum(totals, axis=0).round(6), *peak)
                if label != 'linear':
                    assert peak.max() < 1e-6
                volumes[label] = np.sum(vol, axis=0)
            print(seed, 'paired change in ocean delivery, inland lakes, all lakes (km3)',
                  *(volumes['paired']-volumes['linear']).round(6))


if __name__ == '__main__':
    main()
