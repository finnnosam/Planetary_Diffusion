"""Match consumed oceanic material to a closing trench on the same ordered plate pair."""
import numpy as np

from planet_grid.jit import njit
from planet_grid.fields import nearest_nodes
from planet_tectonics import ocean_area
from planet_tectonics.mantle_flow import thermal_mass_excess
from planet_tectonics.params import COLLISION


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
    area = pl.ocean_m2 if ocean_area.claim_rule(sim) == 'footprint' else sim.g.area
    sim._slab_losses.append((np.full(i.size, pl.id, dtype=np.int64), i, pl.born[i].astype(float),
                             wn[i], previous, gone[i], fresh, area[i], pl.under[i]))


def _front(sim):
    i = np.flatnonzero(sim.trench & ~sim.world['cont'] & (sim.conv_rate > 0.) &
                       (sim.b_other >= 0) & (np.linalg.norm(sim.b_normal, axis=1) > 0.))
    return i, sim.owner[i], sim.b_other[i], sim.conv_rate[i], sim.b_normal[i]


def _motion_ids(ids, aliases):
    if not aliases:
        return ids
    lookup = np.arange(int(ids.max(initial=0))+1, dtype=np.int64)
    for grid, motion in aliases.items():
        if grid < lookup.size:
            lookup[grid] = motion
    return lookup[ids]


def _covered_front(sim, node, down, over, active):
    """Closing domain edges covered by the overriding continent on both sides.

    The surface classifier sees a collision. Require actual incoming ocean
    projected onto that edge, with the same two motions in the same order.
    This supplies candidate geometry only. The loss ledger still controls
    confirmation, area and mass, and surface classification is untouched.
    """
    i = np.flatnonzero(active & (sim.btype[node] == COLLISION) & sim.world['cont'][node]
                       & (sim.conv_rate[node] > 0.) & (sim.b_other[node] >= 0))
    a = _motion_ids(down[i], sim._front_aliases)
    b = _motion_ids(over[i], sim._front_aliases)
    n = node[i]
    use = (a != b) & (sim.owner[n] == a) & (sim.b_other[n] == b)
    cells = np.unique(n[use])
    cells = cells[np.linalg.norm(sim.b_normal[cells], axis=1) > 0.]
    return cells, sim.owner[cells], sim.b_other[cells], sim.conv_rate[cells], sim.b_normal[cells]


def finish(sim, *, deposit=True):
    """Commit only verified crossings. Hidden sites remain provisional until actual consumption."""
    g, p = sim.g, sim.p
    last = getattr(sim, '_slab_front', None)
    front = sim._slab_front = _front(sim)
    rule = getattr(sim, 'crossing_rule', 'domain')
    material = rule != 'domain' and hasattr(sim, 'material_owner')
    incoming = material and rule == 'incoming'
    last_covered = getattr(sim, '_slab_covered', None)
    if incoming:
        sim._slab_covered = None
    last_aliases = getattr(sim, '_front_aliases', None)
    if material:
        sim._front_aliases = sim._crossing_aliases
        del sim._crossing_aliases
    old = getattr(sim, '_slab_pending', None)
    losses = sim._slab_losses
    del sim._slab_losses, sim._slab_rotation
    sim._slab_pending = None
    if deposit:
        sim.slab_supply = dict(removed_kg=0., matched_kg=0., supplied_kg=0., removed=0, matched=0,
                               last_free=0, first_hidden=0, at_removal=0, removed_m2=0., matched_m2=0.)
    if not losses:
        return
    down, site, born, node, previous, gone, fresh, area, under = (
        np.concatenate(x) for x in zip(*losses, strict=True))
    # Burial is decided on the physical rasters. A motion domain can
    # still belong to the descending plate at the overlap point.
    over = (sim.material_owner if material else sim.owner)[node]
    key = down*g.size+site
    cell = np.full(key.size, -1, dtype=np.int64)
    speed = np.zeros(key.size)
    direction = np.zeros((key.size, 3))
    entry = np.full(key.size, float(sim.t))
    source = np.zeros(key.size, dtype=np.int8)
    # The cover at confirmation can differ from the motion pair that
    # supplied the trench normal and speed. Keep those observations together.
    front_down = np.full(key.size, -1, dtype=np.int64)
    front_over = np.full(key.size, -1, dtype=np.int64)
    front_time = np.full(key.size, np.nan)
    fields = (cell, speed, direction, entry, source, front_down, front_over, front_time)
    if old is not None:
        # A plate address can be reused. Preserve only the same continuously buried crust.
        keys, formation, *saved = old
        _, i, j = np.intersect1d(key, keys, assume_unique=True, return_indices=True)
        keep = ~fresh[i] & (born[i] == formation[j])
        i, j = i[keep], j[keep]
        # Earlier checkpoints lack the three observation fields. Preserve
        # their match and leave its original motion pair unknown.
        if len(saved) == 5:
            saved.extend((np.full(keys.size, -1), np.full(keys.size, -1), np.full(keys.size, np.nan)))
        for field, prior in zip(fields, saved, strict=True):
            field[i] = prior[j]

    checks = [(1, last, previous, fresh), (2, front, node, fresh)]
    if material and rule == 'burial':
        checks.append((4, front, node, ~fresh & ~gone))
    if incoming:
        # Exclude isolated remnants retained beyond the normal confirmation
        # window. An already hidden site can reveal a crossing between frames.
        active = (area > 0) & (fresh | (~gone & (under <= p['hidden_steps'])))
        covered = sim._slab_covered = _covered_front(sim, node, down, over, active)
        checks.extend([(5, last_covered, previous, fresh & active),
                       (6, covered, node, fresh & active),
                       (7, covered, node, ~fresh & active)])
    checks.append((3, front, node, gone))
    if incoming:
        checks.append((8, covered, node, gone & (area > 0) & (under <= p['hidden_steps']+1)))
    for kind, table, at, eligible in checks:
        if table is None:
            continue
        i = np.flatnonzero(eligible & (cell < 0) & (at >= 0))
        if not i.size:
            continue
        cells, donor, host, rate, normal = table
        # Match by the motion pair at this date. Never coalesce
        # material addresses in the pending ledger.
        lo, hi = down[i], over[i]
        if material:
            aliases = last_aliases if kind in (1, 5) else sim._front_aliases
            lo, hi = _motion_ids(lo, aliases), _motion_ids(hi, aliases)
        hit, dist, reach = match_trenches(g, at[i], lo, hi, cells, donor, host, rate, p['dt_myr'])
        ok = dist <= reach
        i, j = i[ok], hit[ok]
        cell[i], speed[i], direction[i], source[i] = cells[j], rate[j], normal[j], kind
        front_down[i], front_over[i] = donor[j], host[j]
        front_time[i] = sim.t - (p['dt_myr'] if kind in (1, 5) else 0.)
    pending = ~gone & (cell >= 0)
    if pending.any():
        sim._slab_pending = tuple(x[pending] for x in (key, born, *fields))
    # Measured mantle flow already received its rate-times-length source.
    # Only the burial history is needed to continue contacts in that mode.
    if not deposit or not gone.any():
        return
    accepted = gone & (cell >= 0)

    def mass(mask, age):
        return area[mask]*thermal_mass_excess(age, p['rho_mantle'], p['rho_water'])

    delivered = mass(accepted, entry[accepted]-born[accepted])
    removed = mass(gone, sim.t-born[gone])
    sim.slab_supply.update(removed_kg=float(removed.sum()), matched_kg=float(removed[accepted[gone]].sum()),
                           supplied_kg=float(delivered.sum()), removed=int(gone.sum()), matched=int(accepted.sum()),
                           removed_m2=float(area[gone].sum()), matched_m2=float(area[accepted].sum()),
                           last_free=int((source[accepted] == 1).sum()), first_hidden=int((source[accepted] == 2).sum()),
                           at_removal=int((source[accepted] == 3).sum()))
    if material and rule == 'burial':
        sim.slab_supply['while_hidden'] = int((source[accepted] == 4).sum())
    if incoming:
        sim.slab_supply['covered'] = int((source[accepted] >= 5).sum())
    sim.mantle.flow.record.deposit(g.xyz[cell[accepted]], direction[accepted], delivered,
                                   speed[accepted], entry[accepted])
