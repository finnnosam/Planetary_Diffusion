"""Bound the arriving area, preserving the receiving plate's own columns."""
from pathlib import Path
import sys

import numpy as np

from planet_grid.jit import njit
from planet_tectonics.graphops import nearest_label

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p196-weld'))
from balance import potential, transport


@njit(cache=True)
def groups(n, u, v):
    labels = np.arange(n)
    for e in range(len(u)):
        i, j = u[e], v[e]
        while labels[i] != i:
            i = labels[i]
        while labels[j] != j:
            j = labels[j]
        labels[max(i, j)] = min(i, j)
    for i in range(n):
        labels[i] = labels[labels[i]]
    return labels


def distribute(supply, capacity, mass, u, v, weight, distance):
    """Keep all arrivals that fit. Export only from full sites, in mean-cell units."""
    assert np.all(supply >= 0.) and np.all(capacity > 0.)
    assert np.all(mass >= 0.)
    np.testing.assert_allclose(mass[:, 0], supply)
    n = len(supply)
    zero = dict(steps=0, travel=0., displaced=0., crystal=0., saturated=0.)
    if np.all(supply <= capacity):
        return mass, zero
    tag = groups(n, u, v)
    source = np.bincount(tag, weights=supply, minlength=n)
    room = np.bincount(tag, weights=capacity, minlength=n)
    surplus = np.maximum(0., source-room)
    exact = source[tag] >= room[tag]
    limit = capacity*np.maximum(1., source[tag]/room[tag])
    active = (supply > limit) | exact
    # On a fully covered component the Poisson problem determines
    # pressure up to a constant. Else pin all sites with spare room.
    pin = exact & (tag == np.arange(n))
    for iteration in range(n+1):
        p = potential(u, v, weight, supply-limit, np.flatnonzero(~active | pin))
        assert np.all(p[~exact] >= -1.e-8)
        flux = weight*(p[u]-p[v])
        keep = supply-np.bincount(u, weights=flux, minlength=n)+np.bincount(v, weights=flux, minlength=n)
        too_full = (~active) & (keep > limit+1.e-10)
        if not too_full.any():
            break
        active |= too_full
    else:
        raise ValueError('No stable set of full receivers')
    assert np.all(keep >= 0.) and np.all(keep <= limit+1.e-8)
    np.testing.assert_allclose(keep[active], limit[active], rtol=1.e-8)
    src = np.where(flux > 0, u, v)
    dst = np.where(flux > 0, v, u)
    q = np.abs(flux)
    order = np.argsort(src, kind='stable')
    indptr = np.r_[0, np.bincount(src, minlength=n).cumsum()]
    # Cells receiving nothing have zero pressure, no outgoing flux
    # and no mass. Keep a nonzero denominator in the shared routine.
    denom = np.where(keep > 0., keep, 1.)
    result = transport(mass, denom, np.argsort(-p), indptr, dst[order], q[order])
    np.testing.assert_allclose(result[:, 0], keep, atol=1.e-10, rtol=1.e-8)
    np.testing.assert_allclose(result.sum(0), mass.sum(0), atol=0., rtol=1.e-9)
    assert np.all(result >= 0.)
    return result, dict(steps=iteration+1, travel=float(distance@q),
                        displaced=float(np.maximum(supply-keep, 0.).sum()),
                        crystal=float(np.maximum(mass[:, 1]-result[:, 1], 0.).sum()),
                        saturated=float(surplus.sum()))


def remap(sim, small, k, j, big, sh, apply):
    """Read the ordinary weld's five shares and add the represented source area as a tracer."""
    g = sim.g
    a = g.area
    unit = a.mean()
    use = small.cont[j]
    take, read = k[use], j[use]
    pulled = np.bincount(read, weights=a[take], minlength=g.size)
    exposed = small.mask & small.cont & (sim.owner[sim._forward_nodes(small)] == small.id)
    donors = (pulled > 0) | exposed
    if not donors.any():
        return
    if not len(read):
        raise ValueError('No continental receiver for exposed column')
    orphans = np.flatnonzero(exposed & (pulled == 0))
    original = np.where(pulled > 0, a, 0.)
    if len(orphans):
        nearest, _ = nearest_label(np.where(pulled > 0, np.arange(g.size), -1), g.nbr, g.dist)
        np.add.at(original, nearest[orphans], a[orphans])

    # Group all readers of one source, preserving the existing lookup.
    # A continental node with no reader can accept some buried material.
    key = np.where(big.mask & big.cont, np.arange(g.size)+g.size, -1)
    key[take] = read
    nodes = np.flatnonzero(key >= 0)
    ids, inv = np.unique(key[nodes], return_inverse=True)
    incoming = ids < g.size
    live = ids[incoming]
    cap = np.bincount(inv, weights=a[nodes]/unit)
    source = np.zeros(len(ids))
    source[incoming] = original[live]/unit
    names = list(sh)
    assert names[0] == 'thick'
    mass = np.zeros((len(ids), len(names)+1))
    mass[:, 0] = source
    for c, name in enumerate(names, 1):
        mass[incoming, c] = sh[name][live]*cap[incoming]
        np.testing.assert_allclose(mass[:, c].sum()*unit, a[donors]@getattr(small, name)[donors], rtol=1.e-9)
    assert sim.p['arc_load_rule'] == 'reset' and not mass[:, 1+names.index('arc_load')].any()
    if np.all(source <= cap):
        result, info = mass, dict(steps=0, travel=0., displaced=0., crystal=0., saturated=0.)
    else:
        rel = np.full(g.size, -1, int)
        rel[nodes] = inv
        nb = g.nbr[nodes]
        q, z = np.nonzero((nb > nodes[:, None]) & (rel[nb] >= 0) & (rel[nb] != inv[:, None]))
        left, right = nodes[q], nb[q, z]
        dist = g.dist[left, z]
        weight = np.sqrt(a[left]*a[right])/dist**2
        result, info = distribute(source, cap, mass, rel[left], rel[right], weight, dist)
    accept = ~incoming & (result[:, 0] > 0.)
    dest = ids[accept]-g.size
    changed = incoming & np.any(result != mass, axis=1)
    if apply and info['steps']:
        for c, name in enumerate(names, 1):
            sh[name][ids[changed]] = result[changed, c]/cap[changed]
            arr = getattr(big, name)
            arr[dest] += (result[accept, c]/cap[accept]).astype(arr.dtype)

    return dict(src=small.id, dst=big.id, donors=int(donors.sum()), orphan=len(orphans),
                area_km2=float(source.sum()*unit/1.e6), volume_km3=float(mass[:, 1].sum()*unit/1.e9),
                over_km2=float(np.maximum(source-cap, 0.).sum()*unit/1.e6),
                excess_km3=float((mass[:, 1]*np.maximum(source-cap, 0.)/np.maximum(source, 1.e-20)).sum()*unit/1.e9),
                moved_km2=info['displaced']*unit/1.e6, moved_km3=info['crystal']*unit/1.e9,
                beyond_km2=info['saturated']*unit/1.e6, travel_km=info['travel']/source.sum()/1.e3,
                max_ratio=float((source/cap).max()), after_ratio=float((result[:, 0]/cap).max()),
                before=float((mass[:, 1]/cap).max()), after=float((result[:, 1]/cap).max()),
                under_km2=float(result[accept, 0][big.under[dest] > 0].sum()*unit/1.e6), steps=info['steps'])
