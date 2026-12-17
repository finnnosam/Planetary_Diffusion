"""Local plate-boundary geometry for the prescribed Earth driver only.

No reference subduction polarity, ocean ages or named plates are used.
"""
from functools import lru_cache

import numpy as np

from planet_grid.fields import nearest_nodes
from scripts.historical_start import reconstruction


@lru_cache(maxsize=1)
def _inputs():
    return reconstruction()


@lru_cache(maxsize=2)
def lines(age, spacing):
    """Unordered adjacent motions and line samples, in mantle coordinates."""
    import pygplates as pg

    model, features = _inputs()
    resolved, shared = [], []
    pg.resolve_topologies(features, model, resolved, float(age), shared)
    rows = []
    for section in shared:
        feature = section.get_feature()
        kind = feature.get_feature_type()
        if kind not in (pg.FeatureType.gpml_transform, pg.FeatureType.gpml_subduction_zone,
                        pg.FeatureType.gpml_mid_ocean_ridge):
            continue
        for segment in section.get_shared_sub_segments():
            plates = tuple(sorted({p.get_feature().get_reconstruction_plate_id()
                                   for p in segment.get_sharing_resolved_topologies()}))
            if len(plates) != 2:
                continue
            curve = segment.get_resolved_geometry()
            points = np.array([p.to_xyz() for p in curve.to_tessellated(spacing).get_points()])
            if len(points) < 2:
                continue
            mid = points[:-1]+points[1:]
            mid /= np.linalg.norm(mid, axis=1)[:, None]
            rows.append((str(kind), str(feature.get_feature_id()), plates, mid, curve))
    return rows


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


def attachment(points, curves, rotations):
    """Which of the two rotations transports this very same trench?

    Only accept geometric coincidence (sub-metre tolerance on Earth).
    Ambiguous and migrating segments give no constraint.
    """
    import pygplates as pg

    hits = []
    for rotation in rotations:
        prev = points@rotation
        hits.append(np.array([any(pg.GeometryOnSphere.distance(pg.PointOnSphere(*x), c) < 1.e-7
                                  for c in curves) for x in prev]))
    return np.where(hits[0] == hits[1], -1, hits[1].astype(int))


class Contacts:
    """One prescribed step. Resolve the two independent geometric constraints.

    Plate IDs inside this object address the primary motion grids. Reads
    and overlap votes always point back to actual material grids.
    """

    def __init__(self, sim, age, primary, rotations, departure, aliases, rule):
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
        self.vote_base = len(sim.plates) if rule == 'junction' else None
        if rule in ('continuity', 'junction'):
            self.stats['continued_burials'] = 0
            self._remember(sim)
        before = lines(age, self.h/2)
        previous = {}
        for kind, key, pair, xyz, curve in before:
            if kind == 'gpml:MidOceanRidge':
                self.ridges.append(xyz)
            if kind == 'gpml:SubductionZone':
                previous.setdefault(key, []).append(curve)
            if (rule != 'trench' and kind in ('gpml:Transform', 'gpml:SubductionZone')
                    and all(p in primary for p in pair)):
                a, b = (primary[p] for p in pair)
                self.segments.append((a, b, xyz, kind == 'gpml:Transform'))
        if rule != 'transform':
            self._attach(age, primary, previous)

    def _attach(self, age, primary, previous):
        rotations = self.rotations
        for kind, key, pair, xyz, _ in lines(age-1, self.h/2):
            if kind != 'gpml:SubductionZone' or key not in previous or not all(p in primary for p in pair):
                continue
            a, b = (primary[p] for p in pair)
            ra, rb = rotations[a], rotations[b]
            side = attachment(xyz, previous[key], (ra, rb))
            if not (side >= 0).any():
                continue
            motion = np.linalg.norm(xyz@ra-xyz@rb, axis=1)
            reach = self.h+np.maximum(self.h, motion)
            winner = np.choose(side+1, [-1, a, b])
            self.front.setdefault(tuple(sorted((a, b))), []).append(np.column_stack((xyz, winner, reach)))
        self.front = {k: np.vstack(v) for k, v in self.front.items()}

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
        table = self.front.get(tuple(sorted((a, b))))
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
        from planet_tectonics.params import SUBDUCTION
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
