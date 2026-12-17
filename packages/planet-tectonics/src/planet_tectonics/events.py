"""PlateSim, plate events: splitting, merging, detached pieces and welds (B-b), rifting of plates and subduction
initiation."""
import numpy as np

from planet_grid import fields

from planet_tectonics.graphops import (components, nearest_label, shortest_paths, spread_columns, trace_cut,
                                      two_big_pieces)
from planet_tectonics.params import COLLISION, RIDGE, SUBDUCTION

SPLIT_L_MIN_KM = 200.   # split_rule 'earth': margins shorter than this (~2 nodes a side) count as this long
CHORD_SECTORS = 72      # rift_line 'chord': directions from the nucleus binned at 5 degrees (a discretisation)


class EventsMixin:
    """PlateSim, plate events: splitting, merging, detached pieces and welds (B-b), rifting of plates and subduction
    initiation."""

    def split(self, pl, part_world, rel_speed_cm_yr, kind):
        """Split plate `pl`: the world nodes in part_world (owned by pl) become a new plate in the same frame (no
        resampling). The two parts get Euler vectors differing by rel_speed (positive: diverge, negative: converge),
        about the pole 90 degrees from both parts' centroids."""
        g = self.g
        own = self.owner == pl.id
        part = part_world & own
        rest = own & ~part
        if part.sum() < 4 or rest.sum() < 4:
            return None
        wn = self._forward_nodes(pl)
        lab = part[wn] & pl.mask
        new = self._new_plate(pl.axis, pl.speed)
        new.Q = pl.Q.copy()
        for name in ('mask', 'cont', 'thick', 'born', 'orog', 'under', 'sed', 'slab', 'therm', 'rock', 'cold', 'arc_load'):
            arr = getattr(pl, name)
            na = getattr(new, name)
            na[lab] = arr[lab]
        if hasattr(pl, 'ocean_m2'):
            new.ocean_m2 = np.where(lab, pl.ocean_m2, 0.)
            pl.ocean_m2[lab] = 0.
        reads = getattr(self, '_seam_reads', {})
        if pl.id in reads:
            # A split preserves material coordinates exactly on the child.
            from planet_tectonics.contacts import transfer_reads
            moved = np.flatnonzero(lab)
            transfer_reads(reads, pl.id, moved, new.id, moved)
        pl.mask[lab] = False; pl.cont[lab] = False
        pl.arc_load[lab] = 0.
        pl.slab[lab] = 0                                 # the slab count went with the crust (it lives on own crust only)
        c1 = (g.area[rest, None]*g.xyz[rest]).sum(0); c1 /= np.linalg.norm(c1)
        c2 = (g.area[part, None]*g.xyz[part]).sum(0); c2 /= np.linalg.norm(c2)
        d = np.cross(c1, c2)
        if np.linalg.norm(d) < 1e-9:
            d = self.rng.normal(size=3)
        d = d/np.linalg.norm(d)*rel_speed_cm_yr
        base = self._omega_vec(pl)
        self._set_omega(pl, base-d/2)
        self._set_omega(new, base+d/2)
        self.owner = np.where(part, new.id, self.owner)
        self.events.append({'t': self.t, 'kind': kind, 'plate': int(pl.id), 'new_plate': int(new.id),
                            'area_mkm2': float(g.area[part].sum()/1e12)})
        return new


    def _merge_events(self):
        g, p = self.g, self.p
        coll = np.flatnonzero(self.btype == COLLISION)
        contact = {}
        if coll.size:
            nb = g.nbr[coll]
            ok = nb >= 0
            a = np.repeat(self.owner[coll][:, None], nb.shape[1], 1)
            b = self.owner[np.where(ok, nb, 0)]
            m = ok & (a != b) & (self.btype[np.where(ok, nb, 0)] == COLLISION)
            pairs, counts = np.unique(np.stack((np.minimum(a[m], b[m]), np.maximum(a[m], b[m])), 1), axis=0, return_counts=True)
            h = np.sqrt(g.area.mean())/1e3
            for (x, y), c in zip(pairs, counts):
                contact[(int(x), int(y))] = c*h/2          # each contact appears from both sides
        prev = getattr(self, 'contact_myr', {})
        self.contact_myr = {k: prev.get(k, 0.)+p['dt_myr'] for k, L in contact.items() if L >= p['merge_contact_km']}
        for (x, y), myr in list(self.contact_myr.items()):
            if myr < p['merge_after_myr']:
                continue
            pa = [q for q in self.plates if q.id == x]; pb = [q for q in self.plates if q.id == y]
            if not pa or not pb:
                continue
            ax, ay = g.area[self.owner == x].sum(), g.area[self.owner == y].sum()
            big, small = (pa[0], pb[0]) if ax >= ay else (pb[0], pa[0])
            if min(ax, ay) > p['merge_max_ratio']*max(ax, ay) or (ax+ay)/1e12 > p['merge_max_area_mkm2']:
                continue
            self.merge(big, small)
            self.contact_myr = {k: v for k, v in self.contact_myr.items() if small.id not in k}


    def merge(self, big, small):
        """Weld `small` onto `big`. Every node of big's raster whose world position lies in small's territory reads
        small's crust there (backward lookup, so the region is filled without holes); where big already holds crust,
        small's continental volume is added to big's thickness. Euler vectors are averaged by area."""
        g = self.g
        v0 = self.continental_volume()
        vs0 = self.continental_sediment_volume()
        wk = self._forward_nodes(big)                                 # big node -> world node
        take = self.owner[wk] == small.id
        k = np.flatnonzero(take)
        j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)      # -> small's raster
        ok = small.mask[j]
        k, j = k[ok], j[ok]
        free = ~big.mask[k]
        cover = self._merge_conservative()
        if cover:                                        # pass 143: small's crust moves whole (see _merge_shares)
            sh, free = self._merge_shares(small, k, j, free, big)
        for name in ('cont', 'thick', 'born', 'orog', 'sed', 'slab', 'therm', 'rock', 'cold', 'arc_load'):
            getattr(big, name)[k[free]] = getattr(small, name)[j[free]]
        if cover:
            for name in ('thick', 'sed', 'rock', 'cold', 'arc_load'):
                arr = getattr(big, name); arr[k[free]] = np.where(small.cont[j[free]], sh[name][j[free]], arr[k[free]])
        big.under[k[free]] = 0
        big.mask[k[free]] = True
        # the old boundary is now inside one plate: every big node whose world position the welded plate owns must
        # hold crust, else later sampling finds cracks along the seam; fill them from the nearest set node
        need = ((self.owner[wk] == big.id) | take) & ~big.mask
        if need.any():
            src_lab = np.where(big.mask, np.arange(g.size), -1).astype(np.int64)
            near, _ = nearest_label(src_lab, g.nbr, g.dist)
            src = near[need]
            big.mask[need] = True
            for name in ('cont', 'thick', 'born', 'orog', 'sed', 'slab', 'therm', 'rock', 'cold', 'arc_load'):
                arr = getattr(big, name); arr[need] = arr[src]
            if cover:                                    # pass 143: the seam takes its crust from its sources
                spread_columns(big, np.flatnonzero(need), src, g.area)
        # Stacking buries the arriving surface. Only the upper plate keeps its arc load.
        both = ~free & small.cont[j] & big.cont[k]
        self.area_ledger['merge'] = self.area_ledger.get('merge', 0.)-float(g.area[k[both]].sum())
        add = sh if cover else {name: getattr(small, name) for name in ('thick', 'sed', 'rock', 'cold', 'arc_load')}
        np.add.at(big.thick, k[both], add['thick'][j[both]].astype(big.thick.dtype))
        np.add.at(big.cold, k[both], add['cold'][j[both]].astype(big.cold.dtype))   # flow_geotherm: stacked, still cold
        if self.p['continental_sediment']:
            np.add.at(big.sed, k[both], add['sed'][j[both]].astype(big.sed.dtype))
            np.add.at(big.rock, k[both], add['rock'][j[both]].astype(big.rock.dtype))
        if self.p.get('merge_hidden', 'drop') == 'stack':
            self._carry_hidden(small)
        # A tiny last island may miss every backward read. With no continental
        # reader, _merge_shares cannot give it to a neighbour. Only the exposed
        # part remains here, since the hidden carry has its own destinations.
        carried = 0
        if cover and not small.cont[j].any() and getattr(self, 'carry_unread', True):
            own = self.owner[self._forward_nodes(small)] == small.id
            ids = np.flatnonzero(small.mask & small.cont & own)
            if ids.size:
                gained = self._carry_columns(small, big, ids)
                self.area_ledger['merge'] += float(g.area[gained].sum()-g.area[ids].sum())
                carried = int(ids.size)
        a_big, a_small =g.area[self.owner == big.id].sum(), g.area[self.owner == small.id].sum()
        self._set_omega(big, (self._omega_vec(big)*a_big+self._omega_vec(small)*a_small)/(a_big+a_small))
        self.owner = np.where(self.owner == small.id, big.id, self.owner)
        self.plates = [q for q in self.plates if q is not small]
        # A resampled weld has no one-to-one successor for the old reads.
        getattr(self, '_seam_reads', {}).pop(small.id, None)
        self.ledger['merge'] = self.ledger.get('merge', 0.)+self.continental_volume()-v0
        self.sed_ledger['merge'] += self.continental_sediment_volume()-vs0
        self.events.append({'t': self.t, 'kind': 'merge', 'plate': int(big.id), 'merged': int(small.id),
                            'area_mkm2': float(a_small/1e12)})
        if carried:
            self.events[-1]['unread_carried'] = carried


    def _merge_conservative(self):
        """merge_weld (pass 156, journal 215): 'shares' moves the small plate's crust whole (_merge_shares, the seam
        by spread_columns, the hidden carry skips nodes the weld read), as claim_rule 'coverage' always does (pass 143).
        'copy' (as built): each big node copies the nearest small node's column, so small nodes read twice are
        duplicated, unread ones lost and the seam fill copies whole columns (seed 1001, -21 Myr: +6.3% of the small
        plate's crust)."""
        rule = self.p.get('merge_weld', 'copy')
        if rule not in ('copy', 'shares'):
            raise ValueError(f"merge_weld {rule!r}: 'copy' or 'shares'")
        return self.p['claim_rule'] == 'coverage' or rule == 'shares'


    def _merge_shares(self, small, k, j, free, big):
        """claim_rule 'coverage' (pass 143, journal 200): merge moves the small plate's continental crust whole. The
        weld reads small's raster at each big node over small's territory (k -> nearest small node j); with two rotated
        grids some small nodes are read twice and some not at all (on seed 1001's twelve merges 0.11 of small's crust
        read by no node, 0.05 read twice). Each continental small node's columns (thickness, sediment, lithified
        sediment) are shared among the big nodes that read it, by area; a node in small's territory that no big node
        reads gives its volume to the nearest small node that is read. Big's oceanic nodes under small's continent take
        the continent, as a weld does. Returns the per-area shares on small's raster and the nodes that take."""
        g = self.g
        a = g.area
        n = g.size
        pulled = np.bincount(j, weights=a[k], minlength=n)
        own = (self.owner[self._forward_nodes(small)] == small.id) & small.mask
        V = {name: getattr(small, name).astype(np.float64)*a*(small.mask & small.cont) for name in ('thick', 'sed', 'rock', 'cold', 'arc_load')}
        orphan = np.flatnonzero(own & small.cont & (pulled == 0))
        if orphan.size:
            lab = np.where((pulled > 0) & small.cont, np.arange(n), -1).astype(np.int64)
            if (lab >= 0).any():
                near, _ = nearest_label(lab, g.nbr, g.dist)
                for name in V:
                    np.add.at(V[name], near[orphan], V[name][orphan])
                    V[name][orphan] = 0.
        sh = {name: np.divide(v, pulled, out=np.zeros(n), where=pulled > 0) for name, v in V.items()}
        take = free | (~big.cont[k] & small.cont[j])
        self._merge_read = pulled > 0                   # moved here: _carry_hidden does not carry them again
        return sh, take


    def _carry_hidden(self, small):
        """merge_hidden 'stack' (pass 125, journal 178): before `small` is deleted, each of its continental nodes whose
        world position another plate P owns (crust underthrust at the suture, almost all under the plate it merges into)
        goes into P's raster at that world position (P's node nearest the small node's world position in P's frame, the
        forward map's inverse). On P's continental crust it stacks (thickness, sediment, lithified sediment); on P's
        oceanic crust or an empty node it takes the node (every field), as _weld does. Several small nodes on one P node:
        the first takes or stacks, the rest stack. Volumes carry through the change of node area (x a(j) / a(k))."""
        g = self.g
        own = self.owner[self._forward_nodes(small)]
        hid = small.mask & small.cont & (own != small.id) & (own >= 0)
        if self._merge_conservative():                 # pass 143: a hidden node the weld read has moved already
            hid &= ~getattr(self, '_merge_read', np.zeros(g.size, bool))
        hid = np.flatnonzero(hid)
        if not hid.size:
            return
        byid = {q.id: q for q in self.plates}
        for pid in np.unique(own[hid]):
            P = byid.get(int(pid))
            if P is None or P is small:
                continue
            self._carry_columns(small, P, hid[own[hid] == pid])


    def _carry_columns(self, small, P, js):
        """Move columns at their rotated positions. Return sites newly occupied by continent."""
        g = self.g
        names = ('cont', 'thick', 'born', 'orog', 'sed', 'slab', 'therm', 'rock', 'cold', 'arc_load')
        kp = fields.nearest_nodes(g, (g.xyz[js]@small.Q.T)@P.Q)
        f = g.area[js]/g.area[kp]
        first = np.zeros(js.size, bool)
        first[np.unique(kp, return_index=True)[1]] = True
        take = first & ~(P.mask[kp] & P.cont[kp])
        kt, jt = kp[take], js[take]
        for name in names:
            getattr(P, name)[kt] = getattr(small, name)[jt]
        for name in ('thick', 'sed', 'rock', 'cold', 'arc_load'):
            arr = getattr(P, name)
            arr[kt] = (getattr(small, name)[jt]*f[take]).astype(arr.dtype)
        P.mask[kt] = True
        P.under[kt] = 0
        st = ~take
        np.add.at(P.thick, kp[st], (small.thick[js[st]]*f[st]).astype(P.thick.dtype))
        np.add.at(P.cold, kp[st], (small.cold[js[st]]*f[st]).astype(P.cold.dtype))
        if self.p['continental_sediment']:
            np.add.at(P.sed, kp[st], (small.sed[js[st]]*f[st]).astype(P.sed.dtype))
            np.add.at(P.rock, kp[st], (small.rock[js[st]]*f[st]).astype(P.rock.dtype))
        return kt


    # ------------------------------------------------------------------ plate pieces (B-b)
    def plate_pieces(self):
        """Every plate's world territory as connected pieces: (plate, component labels, piece areas m^2, index of
        the largest piece) for each plate that owns nodes."""
        g = self.g
        out = []
        for pl in self.plates:
            own = self.owner == pl.id
            if not own.any():
                continue
            lab = components(own, g.nbr)
            sz = np.bincount(lab[lab >= 0], weights=g.area[lab >= 0])
            out.append((pl, lab, sz, int(np.argmax(sz))))
        return out


    def detached_area(self):
        """World area (m^2) of the plate pieces other than each plate's largest."""
        return float(sum(sz.sum()-sz[m] for _, _, sz, m in self.plate_pieces()))


    def _separate_pieces(self):
        """piece_rule 'plates' (B-b): each detached piece with an interior node (all its neighbours on the same
        plate) becomes its own plate if it covers at least piece_min_area_mkm2, else joins the plate around most of
        its edge (_weld)."""
        g, p = self.g, self.p
        floor = p['piece_min_area_mkm2']*1e12
        nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
        st = self.piece_stats = getattr(self, 'piece_stats', {'plates_made': 0, 'welds': 0, 'welded_m2': 0.,
                                                             'crumbs_m2_steps': 0.})
        small = []
        for pl, lab, sz, main in self.plate_pieces():
            if sz.size < 2:
                continue
            ids_all = np.flatnonzero(lab >= 0)
            o = ids_all[np.argsort(lab[ids_all], kind='stable')]
            cuts = np.searchsorted(lab[o], np.arange(sz.size+1))
            for c in range(sz.size):
                if c == main:
                    continue
                ids = o[cuts[c]:cuts[c+1]]
                if not (self.owner[nb[ids]] == pl.id).all(1).any():
                    st['crumbs_m2_steps'] += float(g.area[ids].sum())
                    continue
                if sz[c] >= floor:
                    part = np.zeros(g.size, bool); part[ids] = True
                    new = self.split(pl, part, 0., 'detach')
                    if new is not None:
                        self._wn[new.id] = self._wn[pl.id]          # same frame: same raster -> world map
                        st['plates_made'] += 1
                        continue
                small.append((pl.id, ids))
        groups = {}
        for sid, ids in small:                       # after the splits: the surrounding plate may be a new one
            nn = g.nbr[ids]
            o = self.owner[np.where(nn >= 0, nn, 0)]
            ok = (nn >= 0) & (o != sid)
            if not ok.any():
                continue
            u, cnt = np.unique(o[ok], return_counts=True)
            groups.setdefault((sid, int(u[np.argmax(cnt)])), []).append(ids)
        byid = {q.id: q for q in self.plates}
        for (sid, did), parts in groups.items():
            if sid in byid and did in byid:
                ids = np.concatenate(parts)
                self._weld(byid[sid], byid[did], ids)
                st['welds'] += 1
                st['welded_m2'] += float(g.area[ids].sum())


    def _weld(self, src, dst, ids):
        """Move the world nodes ids (a piece of src) into dst's raster, as merge does for a whole plate: dst's raster
        nodes whose world position is on the piece read src's crust there (backward lookup); where dst already holds
        crust under it, src's crust replaces dst's oceanic crust (subducted) and stacks on its continental crust
        (collision, as merge); dst keeps its motion. Volume changes go to the 'pieces' ledgers."""
        g = self.g
        a = g.area
        part = np.zeros(g.size, bool); part[ids] = True
        wd, ws = self._wn[dst.id], self._wn[src.id]
        k = np.flatnonzero(part[wd])                     # dst raster nodes on the piece
        ro = np.flatnonzero(src.mask & part[ws])         # src raster nodes on the piece

        def vol(pl, r, f):
            return float((f[r].astype(np.float64)*a[r]*(pl.mask[r] & pl.cont[r])).sum())
        names = ('cont', 'thick', 'born', 'orog', 'sed', 'slab', 'therm', 'rock', 'cold', 'arc_load')
        v0 = vol(src, ro, src.thick)+vol(dst, k, dst.thick)
        s0 = vol(src, ro, src.sed)+vol(dst, k, dst.sed)
        if k.size:
            j = fields.nearest_nodes(g, (g.xyz[k]@dst.Q.T)@src.Q)
            ok = src.mask[j]
            k1, j1 = k[ok], j[ok]
            free = ~dst.mask[k1]
            take = free | ~dst.cont[k1]
            stack = ~take & src.cont[j1]
            kt, jt = k1[take], j1[take]
            reads = getattr(self, '_seam_reads', {})
            for pid, replaced in ((src.id, ro), (dst.id, kt)):
                if pid in reads:
                    cells, sites = reads[pid]
                    keep = ~np.isin(sites, replaced)
                    reads[pid] = cells[keep], sites[keep]
            for name in names:
                getattr(dst, name)[kt] = getattr(src, name)[jt]
            dst.mask[kt] = True
            dst.under[kt] = 0
            ks, js = k1[stack], j1[stack]
            np.add.at(dst.thick, ks, src.thick[js])
            np.add.at(dst.cold, ks, src.cold[js])
            if self.p['continental_sediment']:
                np.add.at(dst.sed, ks, src.sed[js])
                np.add.at(dst.rock, ks, src.rock[js])
            for _ in range(3):                           # cracks: copy from a set neighbour (as merge's seam fill)
                need = k[~dst.mask[k]]
                if not need.size:
                    break
                nn = g.nbr[need]
                m = (nn >= 0) & dst.mask[np.where(nn >= 0, nn, 0)]
                has = m.any(1)
                if not has.any():
                    break
                sn = np.take_along_axis(nn, np.argmax(m, 1)[:, None], 1)[:, 0]
                nd, sn = need[has], sn[has]
                for name in names:
                    arr = getattr(dst, name); arr[nd] = arr[sn]
                dst.mask[nd] = True
                dst.under[nd] = 0
        src.mask[ro] = False
        src.cont[ro] = False
        src.arc_load[ro] = 0.
        src.slab[ro] = 0                                 # as split: the count went with the crust
        self.ledger['pieces'] = self.ledger.get('pieces', 0.)+vol(src, ro, src.thick)+vol(dst, k, dst.thick)-v0
        self.sed_ledger['pieces'] = self.sed_ledger.get('pieces', 0.)+vol(src, ro, src.sed)+vol(dst, k, dst.sed)-s0
        self.owner = np.where(part, dst.id, self.owner)


    def _split_events(self):
        g, p, rng, w = self.g, self.p, self.rng, self.world
        dt = p['dt_myr']
        A = g.area
        if p['split_rule'] == 'earth':
            return self._split_events_earth()
        elif p['split_rule'] != 'poisson':
            raise ValueError(f"split_rule {p['split_rule']!r}: 'poisson' or 'earth'")
        for pl in list(self.plates):
            own = self.owner == pl.id
            area = A[own].sum()/1e12
            if area < p['split_min_area_mkm2']:
                continue
            cf = A[own & w['cont']].sum()/A[own].sum()
            rate = p['split_rate_per_myr']*area/100.*(2. if cf > .5 else 1.)
            if rng.uniform() < 1-np.exp(-rate*dt):
                self._rift_plate(pl, own)
                continue
            old = own & ~w['cont'] & (self.t-w['born'] > p['init_age_myr'])
            old_area = A[old].sum()/1e12
            irate = p['init_rate_per_myr']*min(5., old_area/p['init_area_ref_mkm2'])
            if old.sum() >= 4 and rng.uniform() < 1-np.exp(-irate*dt):
                self._initiate_subduction(pl, own, old)


    def _split_events_earth(self):
        """split_rule 'earth' (K, journal 87): a plate's splits across its continent at Earth's rifted-margin production
        (breakup.production_per_mkm2, by time since the start) x its continental area, per km of the candidate split's
        continental margin (both sides): the expected margin made per Myr is Earth's per Mkm^2 while the rate per step
        is small (one split per plate per step at most: at Earth's peak a plate with 60 Mkm^2 of continent and a
        2,000 km margin makes 0.47 of it instead of 0.63). A candidate line is drawn every step for every plate with
        continent (margins shorter than SPLIT_L_MIN_KM count as that long). Splits that cross only ocean keep
        split_rate_per_myr; subduction initiation as 'poisson'. Earth's table by rift_table: 'all' readings or each
        margin's 'first' (pass 149, journal 207)."""
        from planet_tectonics.breakup import production_per_mkm2
        g, p, rng, w = self.g, self.p, self.rng, self.world
        dt = p['dt_myr']
        A = g.area
        prod = production_per_mkm2(self.t-self.t_start, p['rift_table'])
        for pl in list(self.plates):
            own = self.owner == pl.id
            area = A[own].sum()/1e12
            if area < p['split_min_area_mkm2']:
                continue
            Ac = A[own & w['cont']].sum()/1e12
            done = False
            if prod*Ac > 0:
                lab = self._rift_line(pl, own)
                L = self._split_margin_km(own, lab)
                if L > 0 and rng.uniform() < 1-np.exp(-prod*Ac/max(L, SPLIT_L_MIN_KM)*dt):
                    if self.split(pl, lab == 1, self._rift_speed(L), 'rift') is not None:
                        self.rift_margin_km = getattr(self, 'rift_margin_km', 0.)+L
                        if p['rift_line'] in ('chord', 'force'):
                            self.events[-1]['line'] = self._line_kind
                    done = True
            if not done:
                rate = p['split_rate_per_myr']*area/100.
                if rng.uniform() < 1-np.exp(-rate*dt):
                    lab = self._rift_line(pl, own, chord=False)
                    if self._split_margin_km(own, lab) == 0:
                        self.split(pl, lab == 1, p['split_speed_cm_yr'], 'rift')
                        done = True
            if done:
                continue
            old = own & ~w['cont'] & (self.t-w['born'] > p['init_age_myr'])
            old_area = A[old].sum()/1e12
            irate = p['init_rate_per_myr']*min(5., old_area/p['init_area_ref_mkm2'])
            if old.sum() >= 4 and rng.uniform() < 1-np.exp(-irate*dt):
                self._initiate_subduction(pl, own, old)


    def _split_margin_km(self, own, lab):
        """Continental margin a split would make (km, both sides): continental nodes of the plate with a neighbour of
        the plate on the other side of the line, x the graph spacing (the instrument of planet_reviews.rift_production)."""
        g, w = self.g, self.world
        idx = np.flatnonzero(own)                        # the plate's rows only: the same count
        nb = g.nbr[idx]; ok = (nb >= 0) & own[np.maximum(nb, 0)]
        other = ok & (lab[np.maximum(nb, 0)] != lab[idx][:, None])
        return float((w['cont'][idx] & other.any(1)).sum())*float(np.sqrt(g.area.mean()))/1e3


    def _rift_speed(self, margin_km):
        """The relative speed (cm/yr) a split's halves start with: rift_speed_cm_yr when it crosses a continent
        (margin_km > 0) and that is set (> 0), else split_speed_cm_yr (see PARAMS)."""
        p = self.p
        return p['rift_speed_cm_yr'] if margin_km > 0 and p['rift_speed_cm_yr'] > 0 else p['split_speed_cm_yr']


    def _rift_plate(self, pl, own):
        """Two seeds far apart inside the plate; the split follows a wiggled Voronoi line that prefers old sutures."""
        lab = self._rift_line(pl, own)
        speed = self._rift_speed(self._split_margin_km(own, lab)) if self.p['rift_speed_cm_yr'] > 0 else self.p['split_speed_cm_yr']
        self.split(pl, lab == 1, speed, 'rift')


    def _rift_line(self, pl, own, chord=True):
        """The split labels of _rift_plate's line (nearest of the two seeds through the plate; nodes outside it carry
        labels too, as split() always received them), drawn with the run's rng. rift_line 'chord' (and chord True): the
        cut through a continental nucleus (_chord_line); where it finds none, the 'weak' bisector."""
        g, p, rng, w = self.g, self.p, self.rng, self.world
        if p['rift_line'] in ('chord', 'force') and chord:
            lab = self._chord_line(own)
            self._line_kind = 'bisector' if lab is None else getattr(self, '_chord_kind', 'chord')
            st = self.chord_stats = getattr(self, 'chord_stats', {'chord': 0, 'bisector': 0})
            st[self._line_kind] = st.get(self._line_kind, 0)+1
            if lab is not None:
                return lab
        ids = np.flatnonzero(own)
        a = ids[rng.integers(ids.size)]
        dist_a = np.arccos(np.clip(g.xyz[ids]@g.xyz[a], -1, 1))
        b = ids[rng.choice(np.argsort(dist_a)[-max(1, ids.size//10):])]
        weak = np.where(np.isnan(w['orog']), 0., p['suture_weakness'])
        wig = 1+.3*rng.standard_normal(g.size)
        nbc = np.clip(g.nbr, 0, None)
        belt = 1-.5*(weak[:, None]+weak[nbc])
        if p['rift_line'] == 'voronoi':
            cost = np.clip(.5*(wig[:, None]+wig[nbc]), .3, None)*belt
        elif p['rift_line'] in ('weak', 'chord', 'force'):
            st = self._line_strength()
            cost = np.clip(.5*(wig[:, None]+wig[nbc]), .3, None)/(belt*.5*(st[:, None]+st[nbc]))
        else:
            raise ValueError(f"rift_line {p['rift_line']!r}: 'voronoi', 'weak', 'chord' or 'force'")
        cost = np.where(own[:, None] & own[np.clip(g.nbr, 0, None)], g.dist*cost, 1e30)
        lab0 = np.full(g.size, -1, np.int64); lab0[a] = 0; lab0[b] = 1
        lab, _ = nearest_label(lab0, g.nbr, cost)
        return lab


    def _chord_line(self, own):
        """rift_line 'chord' (seventy-second pass, journal 95): a rift nucleates at a point of the continent and
        propagates both ways until it reaches the plate's free edge; plate forces act at the plate's edges, so the cut
        that needs the least force through the nucleus breaks first. The nucleus: a random continental node of the plate
        with all its neighbours in the plate. The cost of an edge: as 'weak' (length x wiggle / strength). The cut: the
        cheapest pair of cheapest paths from the nucleus to the plate's edge whose ends lie more than 90 degrees apart
        as seen from the nucleus (two branches leaving opposite ways) and that leaves a plate on both sides (at least
        piece_min_area_mkm2, the model's smallest plate: cheaper cuts near the edge would only cut crumbs), diagonal
        steps filled to axis steps so the cut closes. The new plate is the second-largest piece the cut leaves (the
        rest stays with the plate). Labels as _rift_line (1 = the new part), or None when no cut qualifies.
        rift_line 'force' (seventy-third pass, journal 96): the same nucleus and candidates, but the cut that breaks is
        the one closest to failure, the opening force it must transmit over its strength (_cut_tension / the cut's
        cost), not the weakest alone: a cut that only trims a corner carries almost no force. Candidates are ranked by
        that ratio read on the plate's sectors as seen from the nucleus (prefix sums; _force_order) and checked exactly
        in that order: the first that leaves a plate on both sides and is in tension (exact) breaks (its kind 'force');
        when none is in tension (a plate without boundary forces pulling it apart: an overriding continent under the
        fit's zero slab suction), the cheapest cut as 'chord' (kind 'chord')."""
        g, p, rng, w = self.g, self.p, self.rng, self.world
        # the plate's own rows only (journal 133: the same numbers, element by element, as on the whole graph; rows
        # of other nodes are never read, since every edge leaving the plate is closed)
        idx = np.flatnonzero(own)
        nbo = g.nbr[idx]; okn = nbo >= 0; nbc = np.clip(nbo, 0, None)
        inside = np.zeros(g.size, bool)
        inside[idx] = np.all(~okn | own[nbc], 1)
        cand = np.flatnonzero(inside & w['cont'])
        if cand.size == 0:
            return None
        s = cand[rng.integers(cand.size)]
        weak = np.where(np.isnan(w['orog']), 0., p['suture_weakness'])
        wig = 1+.3*rng.standard_normal(g.size)
        belt = 1-.5*(weak[idx][:, None]+weak[nbc])
        st = self._line_strength()
        co = np.clip(.5*(wig[idx][:, None]+wig[nbc]), .3, None)/(belt*.5*(st[idx][:, None]+st[nbc]))
        buf = getattr(self, '_chord_cost_buf', None)
        if buf is None or buf.shape != g.nbr.shape:
            buf = self._chord_cost_buf = np.full(g.nbr.shape, 1e30)
        buf[idx] = np.where(okn & own[nbc], g.dist[idx]*co, 1e30)
        d, pred = shortest_paths(int(s), g.nbr, buf)
        ends = np.flatnonzero(own & ~inside & (d < 1e29))
        if ends.size < 2:
            return None
        x = g.xyz[s]
        u = np.cross(x, [0., 0., 1.]) if abs(x[2]) < .9 else np.cross(x, [1., 0., 0.])
        u /= np.linalg.norm(u); v = np.cross(x, u)
        ang = np.arctan2(g.xyz[ends]@v, g.xyz[ends]@u)
        sec = np.floor((ang+np.pi)/(2*np.pi)*CHORD_SECTORS).astype(np.int64) % CHORD_SECTORS
        best = {}
        for k in np.argsort(d[ends], kind='stable'):
            best.setdefault(int(sec[k]), k)
        ks = np.array(sorted(best.values()))
        ia, ib = np.triu_indices(ks.size, 1)
        da = np.abs(ang[ks[ia]]-ang[ks[ib]]); da = np.minimum(da, 2*np.pi-da)
        keep = da > np.pi/2
        ia, ib = ia[keep], ib[keep]
        cheap = np.argsort(d[ends[ks[ia]]]+d[ends[ks[ib]]], kind='stable')
        if p['rift_line'] == 'force':
            first = self._force_order(idx, s, u, v, ang[ks[ia]], ang[ks[ib]], d[ends[ks[ia]]]+d[ends[ks[ib]]])
            passes = (('force', first), ('chord', cheap))
        else:
            passes = (('chord', cheap),)
        floor = p['piece_min_area_mkm2']*1e12
        loc = np.full(g.size, -1, np.int64); loc[idx] = np.arange(idx.size)
        lnbr = np.where(okn, loc[nbc], -1)                    # the plate's own subgraph
        Al = g.area[idx]; Aown = Al.sum()
        cut = np.zeros(g.size, bool)
        # the screen (two_big_pieces) sees only pieces that touch the cut: exact when every piece of the uncut plate
        # that could reach floor is crossed by the cut, i.e. at most one such piece and the nucleus in it (the
        # plate's other pieces are crumbs that stay whole)
        comp0 = components(np.ones(idx.size, bool), lnbr)
        big0 = np.flatnonzero(np.bincount(comp0, weights=Al) >= floor*(1.-1e-9))
        screened = big0.size == 0 or (big0.size == 1 and comp0[loc[s]] == big0[0])
        self._chord_tries = 0
        for kind, order in passes:
            self._chord_kind = kind
            for t in order:
                self._chord_tries += 1
                cut[:] = False
                trace_cut(cut, pred, int(s), int(ends[ks[ia[t]]]), g.nbr, g.axis)
                trace_cut(cut, pred, int(s), int(ends[ks[ib[t]]]), g.nbr, g.axis)
                bl = cut[idx]
                if screened and not two_big_pieces(bl, lnbr, Al, floor):
                    continue                             # at most one piece reaches floor: the exact test rejects it too
                comp = components(~bl, lnbr)
                n = comp.max()+1
                if n < 2:
                    continue
                area = np.bincount(comp[comp >= 0], weights=Al[comp >= 0], minlength=n)
                b = int(np.argsort(area)[-2])
                if area[b] < floor or Aown-area[b] < floor:
                    continue
                lab = np.zeros(g.size, np.int64); lab[idx[comp == b]] = 1
                if kind == 'force' and self._cut_tension(own, lab == 1, self._chord_F) <= 0:
                    continue
                return lab
        return None


    def _cut_forces(self):
        """rift_line 'force' (seventy-third pass, journal 96): the boundary forces on every plate as force_law 'torque'
        books them (Forsyth & Uyeda 1975; the coefficients of its fit to Earth's plates, planet_reviews.force_balance_
        earth), read once per step from this step's boundary classification: per node its torque about the centre
        (N m; slab pull on trench nodes toward the other plate, slab suction on overriding nodes, ridge push away from
        oceanic ridges) and the two parts of its drag (basal under every node, keels under continent; slab resistance
        on trench nodes). With rift_traction (pass 103, journal 139) the torque adds the basal traction of the planet's own
        mantle flow (MantleFlow.placed_velocity) through the same basal and keel drag. Returns (tau, weight, q_trench,
        Cb R^2, Cs Ln R^2)."""
        if getattr(self, '_cut_forces_t', None) == self.t:
            return self._cut_forces_v
        from planet_tectonics.boundaries import boundary_frame_ring
        from planet_tectonics.motion import BOUNDARY_NODE_H, YR_S
        g, p = self.g, self.p
        pid = np.array([pl.id for pl in self.plates])
        full = np.full(max(pid.max(), int(self.owner.max()))+1, -1, np.int64); full[pid] = np.arange(pid.size)
        omega = np.stack([pl.omega(g.radius) for pl in self.plates])
        other, nrm = boundary_frame_ring(self.owner, np.maximum(full, 0), omega, g.xyz, g.nbr, g.radius)
        R = g.radius
        Ln = BOUNDARY_NODE_H*np.sqrt(g.area.mean())
        q = np.cross(g.xyz, nrm)
        b = other >= 0
        tr = b & self.trench
        su = b & (self.btype == SUBDUCTION) & ~self.trench
        ri = b & (self.btype == RIDGE) & ~self.world['cont']
        Fsp = p['slab_pull_n_m']
        f = np.where(tr, Fsp, 0.)+np.where(su, p['slab_suction_frac']*Fsp, 0.)-np.where(ri, p['ridge_push_n_m'], 0.)
        tau = (f*Ln*R)[:, None]*q
        w = g.area*(1+(p['keel_drag_factor']-1)*self.world['cont'])
        if p.get('rift_traction', False) and getattr(self, 'mantle', None) is not None and self.mantle.flow is not None:
            # pass 103 (journal 139): the basal traction of the planet's own mantle flow on the plate at rest,
            # C_b (1 + (keel - 1) c) v_flow (motion's basal_traction term), the flow scaled with its topography
            tau = tau+np.cross(g.xyz, self.mantle.flow.placed_velocity()/YR_S)*(p['basal_drag_pa_s_m']*R*w)[:, None]
        Cs = Fsp/(p['slab_terminal_cm_yr']*1e-2/YR_S)
        self._cut_forces_v = (tau, w, np.where(tr[:, None], q, 0.), p['basal_drag_pa_s_m']*R**2, Cs*Ln*R**2)
        self._cut_forces_t = self.t
        return self._cut_forces_v


    @staticmethod
    def _force_feats(x, a, tau, w, qt, cb, cs):
        """Per node: area, area x position (3), torque (3), the drag matrix's six entries (xx yy zz xy xz yz) (13)."""
        M = [cb*w*((i == j)-x[:, i]*x[:, j])+cs*qt[:, i]*qt[:, j] for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]
        return np.column_stack([a, a[:, None]*x, tau]+M)


    @staticmethod
    def _force_open(S, T, R):
        """The opening force (N) across a cut from the summed features S of one side and T of the whole plate (rows):
        the plate moving as one under its boundary forces and its drag (w = M^-1 tau), the cut carries the side's
        torque left over, tau_side - M_side w; its part about the pole that opens the cut the way split() opens it
        (rest centroid x side centroid) over R. Positive: tension. The same from either side."""
        def mat(F):
            m = np.empty(F.shape[:-1]+(3, 3))
            m[..., 0, 0], m[..., 1, 1], m[..., 2, 2] = F[..., 7], F[..., 8], F[..., 9]
            m[..., 0, 1] = m[..., 1, 0] = F[..., 10]; m[..., 0, 2] = m[..., 2, 0] = F[..., 11]
            m[..., 1, 2] = m[..., 2, 1] = F[..., 12]
            return m
        Mt = mat(T)
        try:
            om = np.linalg.solve(Mt, T[4:7])
        except np.linalg.LinAlgError:
            om = np.linalg.lstsq(Mt, T[4:7], rcond=None)[0]
        net = S[..., 4:7]-np.einsum('...ij,j->...i', mat(S), om)
        c1 = T[1:4]-S[..., 1:4]; c2 = S[..., 1:4]
        dd = np.cross(c1, c2)
        n = np.linalg.norm(dd, axis=-1)
        return np.where(n > 0, (net*dd).sum(-1)/np.where(n > 0, n, 1.), 0.)/R


    def _cut_tension(self, own, part, F=None):
        """rift_line 'force': the exact opening force (N) across the cut between part and the rest of the plate own.
        F: the plate's force features, when the caller has them (_force_order's, on the same nodes)."""
        g = self.g
        idx = np.flatnonzero(own)
        if F is None:
            tau, w, qt, cb, cs = self._cut_forces()
            F = self._force_feats(g.xyz[idx], g.area[idx], tau[idx], w[idx], qt[idx], cb, cs)
        return float(self._force_open(F[part[idx]].sum(0), F.sum(0), g.radius))


    def _force_order(self, idx, s, u, v, ang_a, ang_b, cost):
        """rift_line 'force': the candidate cuts in the order they are checked, most nearly failing first: their
        opening force over their cost (the cut's strength), the force read on the plate's nodes between the two ends'
        directions as seen from the nucleus (prefix sums over the nodes sorted by that direction: an approximation of
        the cut's sides, used to rank only). Candidates not in tension by this reading are left out."""
        g = self.g
        tau, w, qt, cb, cs = self._cut_forces()
        F = self._chord_F = self._force_feats(g.xyz[idx], g.area[idx], tau[idx], w[idx], qt[idx], cb, cs)
        an = np.arctan2(g.xyz[idx]@v, g.xyz[idx]@u)
        o = np.argsort(an, kind='stable')
        C = np.vstack([np.zeros(F.shape[1]), np.cumsum(F[o], 0)])
        an = an[o]
        lo = np.searchsorted(an, np.minimum(ang_a, ang_b)); hi = np.searchsorted(an, np.maximum(ang_a, ang_b))
        Fo = self._force_open(C[hi]-C[lo], C[-1], g.radius)
        r = Fo/np.maximum(cost, 1e-30)
        k = np.flatnonzero(Fo > 0)
        return k[np.argsort(-r[k], kind='stable')]


    def _line_strength(self):
        """rift_line 'weak': a node's lithospheric strength relative to Earth's continental mean, C's thermal
        thickness L(t) / lith_ref_km on continental nodes with a thermal age (lithosphere 'thermal_age'), else 1."""
        p, w = self.p, self.world
        if p['lithosphere'] != 'thermal_age':
            return np.ones(self.g.size)
        from planet_tectonics.lithosphere import thickness_km, frame
        age = self.t-w['therm']
        ok = w['cont'] & np.isfinite(age)
        return np.where(ok, thickness_km(np.where(ok, age, 0.), p)/frame(p)[0], 1.)


    def _initiate_subduction(self, pl, own, old):
        """Old ocean breaks away from the rest of its plate and converges on it. init_site 'margin' (as built): on a
        plate with continent, the ocean component holding most of the old floor (it breaks along the coast). 'ocean':
        on a plate with continent, only old floor not touching the continent, along its edge with younger floor."""
        g, p, w = self.g, self.p, self.world
        site = p.get('init_site', 'margin')
        if site not in ('margin', 'ocean'):
            raise ValueError(f"init_site {site!r}: 'margin' or 'ocean'")
        ocean = own & ~w['cont']
        cont = own & w['cont']
        if site == 'ocean' and cont.any():
            lab = components(old, g.nbr)
            nb = g.nbr; okn = nb >= 0
            touch = old & np.any(okn & cont[np.maximum(nb, 0)], 1)
            welded = np.unique(lab[touch])
            free = old & (lab >= 0) & ~np.isin(lab, welded)
            if free.sum() < 4:                          # the old floor is welded to the margin: no initiation
                self.events.append({'t': self.t, 'kind': 'initiation at margin skipped', 'plate': int(pl.id),
                                    'area_mkm2': float(g.area[old].sum()/1e12)})
                return
            target = np.bincount(lab[free], weights=g.area[free]).argmax()
            part = lab == target
        else:
            lab = components(ocean, g.nbr)
            target = np.bincount(lab[old & (lab >= 0)]).argmax()
            part = lab == target
        if (own & ~part).sum() == 0:                     # all-ocean plate: split through the old region instead
            c = (g.area[old, None]*g.xyz[old]).sum(0); c /= np.linalg.norm(c)
            n = np.cross(c, self.rng.normal(size=3)); n /= np.linalg.norm(n)
            part = own & (g.xyz@n > 0)
        new = self.split(pl, part, -p['init_speed_cm_yr'], 'subduction initiation')
        if new is not None:                              # spontaneous initiation: the old slab sinks on its own (Stern 2004)
            self.slab_seed_pairs = getattr(self, 'slab_seed_pairs', set()) | {(min(pl.id, new.id), max(pl.id, new.id))}
