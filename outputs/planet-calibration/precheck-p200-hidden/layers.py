"""Measure extra travel through donor edges and excess area arriving below a continental plate."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import nearest_label

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p199-recipient'))
import capacity
from capacity import distribute


NAMES = ('thick', 'sed', 'rock', 'cold', 'arc_load')


def routes(sim, small, j):
    """Extra contacts via small's raster. Unread cells were assigned by nearest_label."""
    g = sim.g
    sources = np.unique(j[small.cont[j]])
    if not sources.size:
        return None
    donor = small.mask & small.cont & (sim.owner[sim._forward_nodes(small)] == small.id)
    donor[sources] = True
    key = np.full(g.size, -1, int)
    key[sources] = sources
    near, distance = nearest_label(key, g.nbr, g.dist)
    pos = np.full(g.size, -1, int)
    pos[sources] = np.arange(len(sources))
    ids = np.flatnonzero(donor)
    nb = g.nbr[ids]
    a, b = np.nonzero((nb > ids[:, None]) & donor[nb] & (near[ids, None] != near[nb]))
    left, right = ids[a], nb[a, b]
    length = distance[left]+g.dist[left, b]+distance[right]
    w = np.sqrt(g.area[left]*g.area[right])/length**2
    return pos[near[left]], pos[near[right]], w, length


def exposed(sim, small, k, j, big, shares, mode):
    def joint(supply, room, mass, u, v, weight, distance):
        more = routes(sim, small, j)
        assert more is not None
        edges = [np.r_[base, extra] for base, extra in zip((u, v, weight, distance), more, strict=True)]
        return distribute(supply, room, mass, *edges)

    with patch.object(capacity, 'distribute', joint if mode in ('dual', 'both') else distribute):
        return capacity.remap(sim, small, k, j, big, shares, mode in ('capacity', 'dual', 'both'))


def hidden_plan(g, pl, small, js):
    """Track each buried column's host before the ordinary arrival overwrites any empty sites."""
    kp = nearest_nodes(g, (g.xyz[js]@small.Q.T)@pl.Q)
    unit = g.area.mean()
    targets, ix = np.unique(kp, return_inverse=True)
    weight = g.area[js]/unit
    input_area = np.bincount(ix, weights=weight)
    existing = pl.mask & pl.cont
    change = (input_area > g.area[targets]/unit).any()
    if change:
        domain = existing.copy()
        domain[targets] = True
        nodes = np.flatnonzero(domain)
        key = np.full(g.size, -1, int)
        key[nodes] = np.arange(len(nodes))
        nb = g.nbr[nodes]
        x, b = np.nonzero((nb > nodes[:, None]) & domain[nb])
        y = key[nb[x, b]]
        dist = g.dist[nodes[x], b]
        wt = np.sqrt(g.area[nodes[x]]*g.area[nodes[y]])/dist**2
    else:
        nodes = targets
    cap = g.area[nodes]/unit
    pick = np.searchsorted(nodes, targets)
    mass = np.zeros((len(nodes), 1+len(NAMES)))
    mass[pick, 0] = input_area
    for col, name in enumerate(NAMES, 1):
        mass[pick, col] = np.bincount(ix, weights=weight*getattr(small, name)[js])
    assert not mass[:, -1].any()
    if change:
        revised, info = distribute(mass[:, 0], cap, mass, x, y, wt, dist)
    else:
        revised, info = mass, dict(travel=0., displaced=0., crystal=0., saturated=0.)
    used = (mass[:, 0] > 0) | (revised[:, 0] > 0)
    placed = nodes[used]
    old = np.column_stack([np.where(existing[placed], getattr(pl, name)[placed], 0.) for name in NAMES]).astype(float)
    stats = dict(src=small.id, dst=pl.id, n=len(js), receivers=len(targets),
                 area_km2=float(input_area.sum()*unit/1.e6), volume_km3=float(mass[:, 1].sum()*unit/1.e9),
                 over_km2=float(np.maximum(mass[:, 0]-cap, 0.).sum()*unit/1.e6),
                 moved_km2=info['displaced']*unit/1.e6, moved_km3=info['crystal']*unit/1.e9,
                 beyond_km2=info['saturated']*unit/1.e6, travel_km=info['travel']/input_area.sum()/1.e3,
                 before=float((mass[:, 1]/cap).max()), after=float((revised[:, 1]/cap).max()))
    return pl, placed, cap[used], mass[used, 1:], revised[used, 1:], old, stats


def check_plan(pl, dest, cap, mass, revised, old, stats, *, update):
    assert (pl.mask[dest] & pl.cont[dest]).all()
    target = mass.sum(0)

    def error():
        arr = np.column_stack([getattr(pl, name)[dest] for name in NAMES])
        assert np.all(arr >= 0.)
        got = cap@(arr-old)
        np.testing.assert_array_equal(got[target == 0], 0.)
        measured = abs(got-target)/np.where(target == 0., 1., target)
        return float(measured.max())

    stats['original_error'] = error()
    if update:
        change = np.any(revised != mass, 1)
        for col, name in enumerate(NAMES):
            getattr(pl, name)[dest[change]] = old[change, col]+revised[change, col]/cap[change]
    stats['error'] = error()
    return stats


def buried(sim, small, original, log, mode):
    owner = sim.owner[sim._forward_nodes(small)]
    hidden = small.mask & small.cont & (owner != small.id) & (owner >= 0) & ~sim._merge_read
    if not hidden.any():
        return original(sim, small)
    assert sim.p['continental_sediment'] and sim.p['arc_load_rule'] == 'reset'
    lookup = {p.id: p for p in sim.plates}
    plans = [hidden_plan(sim.g, lookup[pid], small, np.flatnonzero(hidden & (owner == pid)))
             for pid in np.unique(owner[hidden])]
    original(sim, small)
    for plan in plans:
        stats = check_plan(*plan, update=mode in ('hidden', 'both'))
        log.append(dict(age=int(-sim.t), **stats))
        if max(stats['error'], stats['original_error']) > 1.e-6:
            print('storage test failed', log[-1], flush=True)
