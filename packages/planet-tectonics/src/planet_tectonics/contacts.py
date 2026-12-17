"""One step of local contact geometry and material accounting on moving plates."""
import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_tectonics.boundaries import boundary_frame_ring, classify_boundaries_ring
from planet_tectonics.params import RIDGE, SUBDUCTION, TRANSFORM


def closest(xyz, samples):
    """Nearest sample on a unit sphere. Bound temporary storage for large plates."""
    j = np.empty(len(xyz), dtype=int)
    batch = max(1, 2**21 // len(samples))
    for start in range(0, len(xyz), batch):
        block = slice(start, start+batch)
        j[block] = (xyz[block]@samples.T).argmax(axis=1)
    return j, np.linalg.norm(xyz-samples[j], axis=1)


def transfer_reads(reads, src, old, dst, new):
    """Follow a one-to-one host transfer before measuring represented area."""
    if src not in reads:
        return
    cells, sites = reads[src]
    take = np.isin(sites, old)
    if take.any():
        order = np.argsort(old)
        j = order[np.searchsorted(old, sites[take], sorter=order)]
        reads[src] = cells[~take], sites[~take]
        other = reads.get(dst, (cells[:0], sites[:0]))
        reads[dst] = np.concatenate((other[0], cells[take])), np.concatenate((other[1], new[j]))


class ContactStep:
    """Geometry uses motion IDs. Each claim and debit uses a real material grid."""

    def __init__(self, sim, rotations, departure, aliases, *, junction, continuity):
        self.g = g = sim.g
        self.h = np.sqrt(g.area.mean())/g.radius
        self.aliases = aliases
        self.front = {}
        self.segments = []
        self.ridges = []
        self.departure = departure
        self.rotations = rotations
        self.stats = dict(transform_reads=0, attached_overlaps=0, attached_edges=0)
        self.pending = []
        self.vote_base = len(sim.plates) if junction else None
        if continuity:
            self.stats['continued_burials'] = 0
            self._remember(sim)

    def _remember(self, sim):
        """Locate a matched, still buried column and its actual cover before rotation."""
        pending = getattr(sim, '_slab_pending', None)
        if pending is None:
            return
        keys, born, _, _, direction, *_ = pending
        down, site = divmod(keys, self.g.size)
        for k, p in enumerate(sim.plates):
            # A fresh grid or a pre-footprint restart has no measured debit yet.
            if not hasattr(p, 'ocean_m2'):
                continue
            j = np.flatnonzero(down == p.id)
            i = site[j]
            valid = (p.mask[i] & ~p.cont[i] & (p.under[i] > 0) & (p.under[i] <= sim.p['hidden_steps'])
                     & (p.ocean_m2[i] > 0) & (p.born[i] == born[j]))
            if valid.any():
                i = i[valid]
                before = nearest_nodes(self.g, self.g.xyz[i]@p.Q.T)
                self.pending.append((k, i, sim.owner[before], direction[j[valid]]))

    def retain(self, sim, claimed, cont, nclaim, top):
        """Outside the line's reach, keep a descending centre under the
        same cover only while both still claim it and motion continues
        into the previously matched trench. Never extend a gap or a tie
        with a third grid. Consumption still requires the usual delay.
        """
        if not self.pending:
            return
        slot = {p.id:k for k, p in enumerate(sim.plates)}
        for k, sites, hosts, direction in self.pending:
            p = sim.plates[k]
            w = sim._forward_nodes(p)[sites]
            eligible = ((nclaim[w] == 2) & (top[w] == k) & claimed[k, w]
                        & ~(claimed[:, w] & cont[:, w]).any(0))
            for host in np.unique(hosts[eligible]):
                if host == p.id or host not in slot:
                    continue
                b = slot[host]
                j = np.flatnonzero(eligible & (hosts == host) & claimed[b, w])
                rel = p.omega(self.g.radius)-sim.plates[b].omega(self.g.radius)
                velocity = np.cross(rel, self.g.xyz[w[j]])
                closing = (velocity*direction[j]).sum(1) > 0
                fallback = self.upper(w[j], p.id, host) < 0
                cells = np.unique(w[j[closing & fallback]])
                top[cells] = b
                self.stats['continued_burials'] += len(cells)

    def upper(self, nodes, a, b):
        """Return a local overriding motion, or -1 to keep the ordinary pair vote."""
        a, b = self.aliases.get(a, a), self.aliases.get(b, b)
        return self._lookup(nodes, self.front.get(tuple(sorted((a, b)))))

    def _lookup(self, nodes, table):
        if table is None:
            return np.full(len(nodes), -1, int)
        j, d = closest(self.g.xyz[nodes], table[:, :3])
        return np.where(d <= table[j, 4], table[j, 3], -1).astype(int)

    def vote(self, nodes, a, b, default_a):
        """Return True for the first material grid, resolving any motion aliases."""
        upper = self.upper(nodes, a, b)
        self.stats['attached_overlaps'] += int((upper >= 0).sum())
        prefer_a = np.where(upper >= 0, upper == self.aliases.get(a, a), default_a)
        # No grid can win more than K-1 local votes. With base K, a
        # secondary point for attachment can only break a tie.
        weight = self.vote_base + (upper >= 0).astype(int) if self.vote_base else 1
        return prefer_a, weight

    def orient(self, sim):
        """Use the actual classifying neighbour, including at junctions."""
        if not self.front:
            return
        ocean = ~sim.world['cont']
        i = np.flatnonzero((sim.btype == SUBDUCTION) & (sim.conv_rate > 0) & ocean & (sim.b_other >= 0))
        nb = self.g.nbr[i]
        i = i[((nb >= 0) & (sim.owner[nb] == sim.b_other[i, None]) & ocean[nb]).any(1)]
        a, b = sim.owner[i], sim.b_other[i]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        for pair in self.front:
            j = i[(lo == pair[0]) & (hi == pair[1])]
            if len(j):
                upper = self.upper(j, *pair)
                take = upper >= 0
                sim.trench[j[take]] = sim.owner[j[take]] != upper[take]
                self.stats['attached_edges'] += int(take.sum())

    def cover(self, sim, idx, claimed):
        """Bridge an unclaimed transform seam with an exposed ocean site.

        Trace both flanks back into this pair. A seam can remain open on
        the next step, when the inverse paths no longer cross each other.
        Require support within one step of the moving line and donor.
        """
        previous = getattr(sim, '_seam_reads', {})
        sim._seam_reads = {}
        if not self.segments:
            return
        g = self.g
        gap = np.flatnonzero(~claimed.any(0))
        best = np.full(len(gap), np.inf)
        carried = np.zeros(g.size, bool)
        for cells, _ in previous.values():
            carried[cells] = True
        ridges = np.vstack(self.ridges) if self.ridges else None
        for a, b, line, transform in self.segments:
            ra, rb = self.rotations[a], self.rotations[b]
            i = np.flatnonzero(np.isin(self.departure[gap], (a, b)))
            if not len(i):
                continue
            xyz = g.xyz[gap[i]]
            u, v = nearest_nodes(g, xyz@ra), nearest_nodes(g, xyz@rb)
            across = (np.isin(self.departure[u], (a, b)) & np.isin(self.departure[v], (a, b))
                      & ~(sim.world['cont'][u] & sim.world['cont'][v]))
            if not transform:
                # A change from transform to trench need not close the gap
                # immediately. Only continue an existing swept footprint.
                across &= carried[u] | carried[v]
            i = i[across]
            if not len(i):
                continue
            xyz = g.xyz[gap[i]]
            reach = self.h+np.linalg.norm(xyz@ra-xyz@rb, axis=1)
            distance = np.minimum(closest(xyz@ra, line)[1], closest(xyz@rb, line)[1])
            near = distance <= reach
            if ridges is not None and near.any():
                x = xyz[near]
                ridge = np.minimum(closest(x@ra, ridges)[1], closest(x@rb, ridges)[1])
                near[near] = distance[near] < ridge
            if not near.any():
                continue
            i, reach = i[near], reach[near]
            for k, p in enumerate(sim.plates):
                if self.aliases.get(p.id, p.id) not in (a, b):
                    continue
                live = np.flatnonzero(p.mask & ~p.cont & (p.under == 0))
                if not len(live):
                    continue
                q = g.xyz[gap[i]]@p.Q
                j, d = closest(q, g.xyz[live])
                take = (d <= reach) & (d < best[i])
                dest = i[take]
                best[dest] = d[take]
                claimed[:, gap[dest]] = False
                claimed[k, gap[dest]] = True
                idx[k, gap[dest]] = live[j[take]]
        cells = gap[np.isfinite(best)]
        for k, p in enumerate(sim.plates):
            w = cells[claimed[k, cells]]
            if w.size:
                sim._seam_reads[p.id] = w, idx[k, w]
        self.stats['transform_reads'] = len(cells)


def inherited_edges(g, cells, owner, other, normal, last):
    """Match the descending side of a closing edge to the last solved trench.

    Search just the same cell and its neighbours. Keep at least one plate
    in the same role and require an aligned normal. A split or replacement
    on one side is allowed. Both plates changing gives no evidence.
    """
    if last is None or not len(last[0]) or not len(cells):
        return cells[:0]
    previous, down, over, _, direction = last
    index = np.full(g.size, -1, int)
    index[previous] = np.arange(len(previous))
    around = np.column_stack((cells, g.nbr[cells]))
    row = index[around]
    a, b = owner[cells, None], other[cells, None]
    aligned = (normal[cells, None]*direction[row]).sum(2) > 0
    supported = ((around >= 0) & (row >= 0) & aligned
                 & ((down[row] == a) | (over[row] == b)))
    return cells[supported.any(1)]


def transported_edges(g, cells, owner, other, normal, rotations, previous, h):
    """Test which flank carried a converging boundary between departure maps.

    Use both sides' projections of each old segment. Only a surviving
    motion can claim attachment, and only when the two predictions are
    distinguishable at this resolution. Store no material references.
    """
    a, b = owner[cells], other[cells]
    # Approximate the interface halfway from each boundary cell to the
    # opposite side, along its classifying normal.
    point = g.xyz[cells]+.5*h*normal[cells]
    point /= np.linalg.norm(point, axis=1)[:, None]
    proposals = np.full((len(cells), 2), -1, int)
    tracks = {}
    for pid in np.union1d(a, b):
        i = np.flatnonzero((a == pid) | (b == pid))
        n = normal[cells[i]]*np.where(a[i] == pid, 1., -1.)[:, None]
        q = point[i]
        if pid in previous:
            projected, alternative, direction = previous[pid]
            j, d = closest(q, projected)
            aligned = (n*direction[j]).sum(1) > 0
            hit = (d <= h) & aligned & (closest(q, alternative)[1] > h)
            proposals[i[hit], (b[i[hit]] == pid).astype(int)] = pid
        partner = np.where(a[i] == pid, b[i], a[i])
        counter = np.empty_like(q)
        for side in np.unique(partner):
            rows = partner == side
            counter[rows] = q[rows]@rotations[side].T
        tracks[pid] = (q@rotations[pid].T, counter, n@rotations[pid].T)
    unique = (proposals >= 0).sum(1) == 1
    return tracks, cells[unique], proposals[unique].max(1)


class LocalContacts(ContactStep):
    """Infer contacts from simulated crust, motion and the preceding trench."""

    def __init__(self, sim):
        if sim.p['boundary_normal'] != 'ring':
            raise ValueError("Local contacts require boundary_normal='ring'")
        g, p = sim.g, sim.p
        if hasattr(sim, '_departure_domains'):
            departure, rotations, aliases = sim._departure_domains
        else:
            departure, aliases = sim.owner, {}
            rotations = {pl.id: rotation(pl.axis, pl.speed*1.e4*p['dt_myr']/g.radius)
                         for pl in sim.plates}
        super().__init__(sim, rotations, departure, aliases, junction=True, continuity=True)
        ids = np.array([pl.id for pl in sim.plates])
        slot = np.zeros(ids.max()+1, np.int64)
        slot[ids] = np.arange(len(ids))
        omega = np.stack([pl.omega(g.radius) for pl in sim.plates])
        # Use this step's velocities and domains. The preceding classification
        # may predate a split, a merger or a change in angular velocity.
        args = (departure, slot, omega, g.xyz, g.nbr)
        other, normal = boundary_frame_ring(*args, g.radius)
        vmin = p['boundary_min_mm_yr']*1.e-3
        cont = sim.world['cont']
        kind, rate, _ = classify_boundaries_ring(*args, sim.world['born'], cont, g.radius, vmin)
        self.ridges = [g.xyz[kind == RIDGE]] if (kind == RIDGE).any() else []
        sliding = np.flatnonzero(kind == TRANSFORM)
        rel = omega[slot[departure[sliding]]]-omega[slot[other[sliding]]]
        speed = np.linalg.norm(np.cross(rel, g.xyz[sliding]), axis=1)*g.radius
        shear = np.sqrt(np.maximum(0., speed**2-rate[sliding]**2))
        sliding = sliding[(shear >= vmin) & (shear > np.abs(rate[sliding]))]
        closing = np.flatnonzero((kind == SUBDUCTION) & (rate > 0))
        last = getattr(sim, '_slab_front', None)
        inherited = inherited_edges(g, closing[~cont[closing]], departure, other, normal, last)
        self.tracks, observed, upper = transported_edges(
            g, closing, departure, other, normal, rotations, getattr(sim, '_contact_tracks', {}), self.h)
        self.stats.update(inherited_edges=len(inherited), transported_edges=len(observed))
        for cells, transform in ((sliding, True), (closing, False)):
            if not transform and not getattr(sim, '_seam_reads', None):
                continue
            for pair, nodes in self._pairs(cells, other):
                self.segments.append((*pair, g.xyz[nodes], transform))
        # Resolve observed motion first. Use the last classified polarity
        # only where there is no measured attachment at this location.
        self.measured = {}
        preference = other.copy()
        preference[observed] = upper
        self._project(self.measured, observed, other, preference)
        self._project(self.front, inherited, other, other)
        # orient() visits every active pair, including those for which
        # motion is the only evidence and there is no fallback table.
        for pair in self.measured:
            self.front.setdefault(pair, None)

    def upper(self, nodes, a, b):
        pair = tuple(sorted((self.aliases.get(a, a), self.aliases.get(b, b))))
        measured = self._lookup(nodes, self.measured.get(pair))
        fallback = measured < 0
        if fallback.any():
            measured[fallback] = self._lookup(np.asarray(nodes)[fallback], self.front.get(pair))
        return measured

    def retain(self, sim, claimed, cont, nclaim, top):
        super().retain(sim, claimed, cont, nclaim, top)
        if hasattr(sim, '_departure_domains'):
            # A separate advected partition already defines the motion.
            return
        # Here the material winner also sets the next velocity domain.
        # Avoid feeding isolated claim reversals back as new boundaries.
        # Prefer an unambiguous plate interior over a fringe or remnant.
        w = np.flatnonzero((nclaim > 1) & ~(cont & claimed).any(0))
        supported = claimed[:, w].copy()
        for k, pl in enumerate(sim.plates):
            j = np.flatnonzero(supported[k])
            if not j.size:
                continue
            before = nearest_nodes(self.g, self.g.xyz[w[j]]@self.rotations[pl.id])
            nb = self.g.nbr[before]
            same = (nb >= 0) & (self.departure[nb] == pl.id)
            supported[k, j] = 2*same.sum(1) > (nb >= 0).sum(1)
        unique = supported.sum(0) == 1
        top[w[unique]] = supported[:, unique].argmax(0)

    def _project(self, target, cells, other, preference):
        g, rotations = self.g, self.rotations
        for pair, nodes in self._pairs(cells, other):
            # Carry the trench with its upper flank. Bound support by the
            # same reach used to match individual columns to a trench.
            rows = []
            for upper, lower in (pair, pair[::-1]):
                j = nodes[preference[nodes] == upper]
                xyz = g.xyz[j]@rotations[upper].T
                sweep = np.linalg.norm(xyz@rotations[lower]-g.xyz[j], axis=1)
                reach = self.h+np.maximum(self.h, sweep)
                rows.append(np.column_stack((xyz, preference[j], reach)))
            target[pair] = np.vstack(rows)

    def _pairs(self, cells, other):
        pairs = np.sort(np.column_stack((self.departure[cells], other[cells])), axis=1)
        for a, b in np.unique(pairs, axis=0):
            yield (a, b), cells[(pairs[:, 0] == a) & (pairs[:, 1] == b)]
