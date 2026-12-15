"""Match consumed oceanic material to a closing trench on the same ordered plate pair."""
import numpy as np

from planet_grid.jit import njit
from planet_grid.fields import nearest_nodes
from planet_tectonics.mantle_flow import thermal_mass_excess


@njit(cache=True)
def _nearest(xyz, sites, cells, order, lo, hi):
    match = np.full(sites.size, -1, np.int64)
    chord = np.full(sites.size, np.inf)
    for q in range(sites.size):
        i = sites[q]
        if i < 0:
            continue
        for j in range(lo[q], hi[q]):
            k = order[j]
            n = cells[k]
            d = ((xyz[i, 0]-xyz[n, 0])**2 + (xyz[i, 1]-xyz[n, 1])**2 + (xyz[i, 2]-xyz[n, 2])**2)
            if d < chord[q]:
                match[q] = k
                chord[q] = d
    return match, np.sqrt(chord)


def match_trenches(g, sites, down, over, cells, donor, host, speed, dt):
    """Return row in the trench table, arc distance and reach in m. Absent pairs have row -1."""
    stride = int(max(over.max(initial=0), host.max(initial=0)))+1
    key = donor.astype(np.int64)*stride+host
    query = down.astype(np.int64)*stride+over
    order = np.argsort(key, kind='stable')
    pairs = key[order]
    hit, chord = _nearest(g.xyz, sites, cells, order,
                          np.searchsorted(pairs, query), np.searchsorted(pairs, query, 'right'))
    h = np.sqrt(g.area.mean())
    dist = np.full(len(sites), np.inf)
    reach = np.zeros(len(sites))
    found = hit >= 0
    dist[found] = 2*g.radius*np.arcsin(np.minimum(1., .5*chord[found]))
    reach[found] = h+np.maximum(h, speed[hit[found]]*dt*1.e6)
    return hit, dist, reach


def begin(sim):
    """Save the departure rotations before the plates move. Only hidden sites need a lookup."""
    sim._slab_rotation = {pl.id: pl.Q.copy() for pl in sim.plates}
    sim._slab_losses = []


def collect(sim, pl, wn, hidden, gone):
    """Read the actual irreversible removal decision, including the isolated-cell exception."""
    i = np.flatnonzero(hidden & ~pl.cont)
    if not i.size:
        return
    fresh = pl.under[i] == 1
    previous = np.full(i.size, -1, dtype=np.int64)
    if fresh.any():
        previous[fresh] = nearest_nodes(sim.g, sim.g.xyz[i[fresh]]@sim._slab_rotation[pl.id].T)
    sim._slab_losses.append((np.full(i.size, pl.id, dtype=np.int64), i, pl.born[i].astype(float),
                             wn[i], previous, gone[i], fresh))


def _front(sim):
    i = np.flatnonzero(sim.trench & ~sim.world['cont'] & (sim.conv_rate > 0.) &
                       (sim.b_other >= 0) & (np.linalg.norm(sim.b_normal, axis=1) > 0.))
    return i, sim.owner[i], sim.b_other[i], sim.conv_rate[i], sim.b_normal[i]


def finish(sim):
    """Commit only verified crossings. Hidden sites remain provisional until actual consumption."""
    g, p = sim.g, sim.p
    last = getattr(sim, '_slab_front', None)
    front = sim._slab_front = _front(sim)
    old = getattr(sim, '_slab_pending', None)
    losses = sim._slab_losses
    del sim._slab_losses, sim._slab_rotation
    sim._slab_pending = None
    sim.slab_supply = dict(removed_kg=0., matched_kg=0., supplied_kg=0., removed=0, matched=0,
                           last_free=0, first_hidden=0, at_removal=0, removed_m2=0., matched_m2=0.)
    if not losses:
        return
    down, site, born, node, previous, gone, fresh = (np.concatenate(x) for x in zip(*losses, strict=True))
    over = sim.owner[node]
    key = down*g.size+site
    cell = np.full(key.size, -1, dtype=np.int64)
    speed = np.zeros(key.size)
    direction = np.zeros((key.size, 3))
    entry = np.full(key.size, float(sim.t))
    source = np.zeros(key.size, dtype=np.int8)
    if old is not None:
        # A plate address can be reused. Preserve only the same continuously buried crust.
        keys, formation, *saved = old
        _, i, j = np.intersect1d(key, keys, assume_unique=True, return_indices=True)
        keep = ~fresh[i] & (born[i] == formation[j])
        i, j = i[keep], j[keep]
        for field, prior in zip((cell, speed, direction, entry, source), saved, strict=True):
            field[i] = prior[j]

    for kind, table, at, eligible in ((1, last, previous, fresh), (2, front, node, fresh),
                                       (3, front, node, gone)):
        if table is None:
            continue
        i = np.flatnonzero(eligible & (cell < 0) & (at >= 0))
        if not i.size:
            continue
        cells, donor, host, rate, normal = table
        hit, dist, reach = match_trenches(g, at[i], down[i], over[i], cells, donor, host, rate, p['dt_myr'])
        ok = dist <= reach
        i, j = i[ok], hit[ok]
        cell[i], speed[i], direction[i], source[i] = cells[j], rate[j], normal[j], kind
    pending = ~gone & (cell >= 0)
    if pending.any():
        sim._slab_pending = tuple(x[pending] for x in (key, born, cell, speed, direction, entry, source))
    if not gone.any():
        return
    accepted = gone & (cell >= 0)
    area = g.area[site]

    def mass(mask, age):
        return area[mask]*thermal_mass_excess(age, p['rho_mantle'], p['rho_water'])

    delivered = mass(accepted, entry[accepted]-born[accepted])
    removed = mass(gone, sim.t-born[gone])
    sim.slab_supply.update(removed_kg=float(removed.sum()), matched_kg=float(removed[accepted[gone]].sum()),
                           supplied_kg=float(delivered.sum()), removed=int(gone.sum()), matched=int(accepted.sum()),
                           removed_m2=float(area[gone].sum()), matched_m2=float(area[accepted].sum()),
                           last_free=int((source[accepted] == 1).sum()), first_hidden=int((source[accepted] == 2).sum()),
                           at_removal=int((source[accepted] == 3).sum()))
    sim.mantle.flow.record.deposit(g.xyz[cell[accepted]], direction[accepted], delivered,
                                   speed[accepted], entry[accepted])
