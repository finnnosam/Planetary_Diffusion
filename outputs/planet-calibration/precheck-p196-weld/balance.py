"""Conservative remap on the small plate's continental graph. No change to the weld mask."""
import numpy as np

from planet_grid.jit import njit
from planet_tectonics.graphops import components, nearest_label


@njit(cache=True)
def potential(src, dst, weight, rhs, pins):
    """Solve for the area flux, fixing one zero potential per connected component."""
    n = len(rhs)
    x = np.zeros(n)
    r = rhs.copy()
    r[pins] = 0.
    if not n or np.abs(r).max() < 1.e-11:
        return x
    diag = np.zeros(n)
    for e in range(len(src)):
        diag[src[e]] += weight[e]
        diag[dst[e]] += weight[e]
    diag[pins] = 1.
    p = r/diag
    dot = (r*p).sum()
    lp = np.zeros(n)
    for _ in range(2*n):
        lp[:] = 0.
        for e in range(len(src)):
            i, j = src[e], dst[e]
            flux = weight[e]*(p[i]-p[j])
            lp[i] += flux
            lp[j] -= flux
        lp[pins] = 0.
        alpha = dot/(p*lp).sum()
        x += alpha*p
        r -= alpha*lp
        if np.abs(r).max() < 1.e-11:
            return x
        z = r/diag
        next_dot = (r*z).sum()
        p = z+(next_dot/dot)*p
        dot = next_dot
    raise ValueError('Area balance did not converge')


@njit(cache=True)
def transport(initial, keep, order, first, neighbours, flow):
    """Split at each site in downstream order. No material can circle back."""
    mass = initial.copy()
    for i in order:
        total = keep[i]
        for e in range(first[i], first[i+1]):
            total += flow[e]
        if total <= 0.:
            raise ValueError('No path from a continental donor')
        for e in range(first[i], first[i+1]):
            j = neighbours[e]
            for k in range(mass.shape[1]):
                mass[j, k] += mass[i, k]*(flow[e]/total)
        for k in range(mass.shape[1]):
            mass[i, k] *= keep[i]/total
    return mass


def balance(g, read, donors, fields):
    """read is area on the receiving grid, indexed by the donor nearest its centre."""
    eligible = read > 0.
    assert np.all(donors[eligible])
    if not eligible.any():
        if donors.any():
            raise ValueError('No continental receiver anywhere')
        return np.zeros_like(fields), {}
    labels = components(donors, g.nbr)
    orphan = donors & ~eligible
    stranded = donors & ~np.isin(labels, np.unique(labels[eligible]))
    take = donors & ~stranded
    ids = np.flatnonzero(take)
    lookup = np.full(g.size, -1)
    lookup[ids] = np.arange(len(ids))
    a = g.area
    if not orphan.any() and np.array_equal(read[ids], a[ids]):
        target = np.zeros_like(fields, dtype=float)
        target[ids] = fields[ids]
        return target, dict(donors=int(donors.sum()), area=a[donors].sum()/1.e6,
                            orphan=0, isolated=0., amplification=1., ratio=1., nearest=0., travel=0.)
    unit = a.mean()
    supply = a[ids]/unit
    demand = read[ids]/unit
    some = demand > 0.
    mass = np.column_stack([supply, fields[ids]*supply[:, None]])
    original = np.zeros(len(ids))
    original[some] = supply[some]
    old_path = lost_path = 0.
    if orphan.any():
        near, d = nearest_label(np.where(eligible, np.arange(g.size), -1), g.nbr, g.dist)
        old_path = d[orphan]@a[orphan]/unit
        np.add.at(original, lookup[near[orphan]], a[orphan]/unit)
        if stranded.any():
            lost_path = d[stranded]@a[stranded]/unit
            v = a[stranded]/unit
            np.add.at(mass, lookup[near[stranded]], np.column_stack([v, fields[stranded]*v[:, None]]))
            supply = mass[:, 0]
    _, pins, group = np.unique(labels[ids], return_index=True, return_inverse=True)
    ratio = np.bincount(group, weights=supply)/np.bincount(group, weights=demand)
    keep = ratio[group]*demand

    # Each undirected neighbour pair once. Solve in mean-cell units.
    nb = g.nbr[ids]
    ii, jj = np.nonzero((nb > ids[:, None]) & take[nb])
    dst = lookup[nb[ii, jj]]
    dist = g.dist[ids[ii], jj]
    wt = np.sqrt(a[ids[ii]]*a[ids[dst]])/dist**2
    x = potential(ii, dst, wt, supply-keep, pins)
    q = wt*(x[ii]-x[dst])
    src, dst = np.where(q > 0, ii, dst), np.where(q > 0, dst, ii)
    q = np.abs(q)
    edges = np.argsort(src, kind='stable')
    first = np.r_[0, np.bincount(src, minlength=len(ids)).cumsum()]
    result = transport(mass, keep, np.argsort(-x), first, dst[edges], q[edges])
    np.testing.assert_allclose(result[:, 0], keep, rtol=1.e-6, atol=0.)
    np.testing.assert_allclose(result.sum(0), mass.sum(0), rtol=1.e-9, atol=0.)
    assert np.all(result >= 0.)
    target = np.zeros_like(fields, dtype=float)
    target[ids[some]] = result[some, 1:]/demand[some, None]
    diag = dict(donors=int(donors.sum()), area=a[donors].sum()/1.e6,
                orphan=int(orphan.sum()), isolated=a[stranded].sum()/1.e6,
                amplification=(original[some]/demand[some]).max(), ratio=ratio.max(),
                nearest=old_path/supply.sum()/1.e3, travel=(lost_path+dist@q)/supply.sum()/1.e3)
    return target, diag
