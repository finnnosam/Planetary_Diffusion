"""PlateSim, composition: which plate owns each world node (claims, scores, ocean-ocean polarity), the world fields,
and the plate-raster update after a step (hidden and consumed crust, collision volume, increments, ledgers)."""
import numpy as np

from planet_grid import fields

from planet_tectonics import ocean_area, slab_supply
from planet_tectonics.crust_kernels import collision_kernel
from planet_tectonics.graphops import fill_label_gaps, nearest_label, plate_holes, spread_columns
from planet_tectonics.lithosphere import compressed_therm, thickened_therm


def _read_ocean_holes(g, plates, idx, claimed, *, motion=None):
    """Cover isolated sampling holes without creating transferable ocean floor.

    A world cell with an actual claimant needs no extra claim. For an
    uncovered cell, use the closest live ocean neighbour surrounding its
    empty inverse site. With motion supplied, also allow an exposed
    neighbour where the previous ocean domain still covers the point.
    The read and its returns refer to that real site.
    """
    gap = np.flatnonzero(~claimed.any(0))
    if not gap.size:
        return
    best = np.full(gap.size, np.inf)
    winner = np.full(gap.size, -1)
    source = np.empty(gap.size, dtype=np.int64)
    for k, pl in enumerate(plates):
        nb = g.nbr[idx[k, gap]]
        if motion is None:
            j = np.flatnonzero(((nb < 0) | pl.mask[nb]).all(1))
        else:
            departure, aliases, ocean, dt = motion
            j = np.flatnonzero(((nb >= 0) & pl.mask[nb] & ~pl.cont[nb] & (pl.under[nb] == 0)).any(1))
            if j.size:
                rot = fields.rotation(pl.axis, pl.speed*1e-2*dt*1e6/g.radius)
                prev = fields.nearest_nodes(g, g.xyz[gap[j]] @ rot)
                j = j[ocean[prev] & (departure[prev] == aliases.get(pl.id, pl.id))]
        if not j.size:
            continue
        sites = nb[j]
        delta = g.xyz[sites] - (g.xyz[gap[j]] @ pl.Q)[:, None, :]
        dist = np.einsum('ijk,ijk->ij', delta, delta)
        dist[(sites < 0) | pl.cont[sites]] = np.inf
        if motion is not None:
            dist[~pl.mask[sites] | (pl.under[sites] != 0)] = np.inf
        col = dist.argmin(1)
        near = dist[np.arange(j.size), col]
        take = near < best[j]
        dst = j[take]
        best[dst] = near[take]
        winner[dst] = k
        source[dst] = sites[take, col[take]]
    ok = winner >= 0
    claimed[winner[ok], gap[ok]] = True
    idx[winner[ok], gap[ok]] = source[ok]


def _collision_roots(pl, gain, cleared, t, p):
    """Apply collision strain once per receiving plate column.

    The area-corrected collision credit is already in pl.thick. It is
    *not* in the world used for this step's surface. Apply its thermal
    response here so the two reach the world together on composition.
    There is no substrate to strain where a credit merely funds a cut.
    """
    j = np.flatnonzero(pl.mask & pl.cont & (gain > 0.))
    if not j.size:
        return
    before = pl.thick[j].astype(np.float64)-gain[j]
    keep = (before > 0.) & np.isfinite(pl.therm[j])
    changed = j[keep]
    ratio = pl.thick[changed]/before[keep]
    pl.therm[changed] = compressed_therm(pl.therm[changed].astype(np.float64), ratio, t, p)
    # Multiple world readers can share this site. A real thermal reset
    # takes precedence regardless of the order of those readers.
    pl.therm[cleared[gain[cleared] > 0.]] = t


def _strain_debit(available, loss, area, target):
    """Redistribute a positive, feasible withdrawal among the same contributing columns.

    When a shared volume correction would exhaust a column, multiply its
    logarithmic thinning strain instead of its lost fraction. The retained
    fraction (1 - loss / available)**scale stays positive for a finite
    stretch. Solve one monotone volume equation for this plate and type.
    Untouched nodes never donate. Without a finite solution, return None
    so the caller keeps the original bounded debit and books its shortfall.
    """
    donors = (loss > 0) & (available > 0)
    mass = available[donors]*area[donors]
    if target >= mass.sum():
        return None
    debit = np.zeros_like(available, dtype=float)
    with np.errstate(divide='ignore'):
        strain = -np.log1p(-np.minimum(loss[donors]/available[donors], 1.))

    def volume(scale):
        return float(np.sum(mass*(-np.expm1(-scale*strain))))

    # Called only when target exceeds the unscaled loss. Bound the
    # search even for subnormal requests on nearly untouched nodes.
    lo, hi = 1., 2.
    while volume(hi) < target:
        if hi >= np.finfo(float).max/2:
            return None
        lo, hi = hi, 2*hi
    for _ in range(52):
        mid = lo+(hi-lo)/2.
        if volume(mid) < target:
            lo = mid
        else:
            hi = mid
    debit[donors] = available[donors]*(-np.expm1(-hi*strain))
    return debit


class CompositionMixin:
    """PlateSim, composition: which plate owns each world node (claims, scores, ocean-ocean polarity), the world fields,
    and the plate-raster update after a step (hidden and consumed crust, collision volume, increments, ledgers)."""

    def _label_boundary(self, mask, lab):
        g = self.g
        nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
        return mask & ((mask[nb] & (lab[nb] != lab[:, None])).any(1))


    def _other_label(self, mask, lab):
        """For each node, the label of the nearest node of a different label within the mask."""
        g = self.g
        nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
        diff = mask[nb] & (lab[nb] != lab[:, None]) & mask[:, None]
        src = np.where(diff.any(1), np.take_along_axis(lab[nb], np.argmax(diff, 1)[:, None], 1)[:, 0], -1)
        out, _ = nearest_label(np.where(mask, src, -1), g.nbr, g.dist)
        return out


    # ------------------------------------------------------------------ composition
    def _claims(self):
        g = self.g
        K = len(self.plates)
        idx = np.empty((K, g.size), np.int64)
        claimed = np.empty((K, g.size), bool)
        for k, pl in enumerate(self.plates):
            idx[k] = fields.nearest_nodes(g, g.xyz@pl.Q)          # Q^T p, as row vectors
            claimed[k] = pl.mask[idx[k]]
        rule = ocean_area.claim_rule(self)
        if rule == 'coverage':
            return self._coverage_claims(idx, claimed)
        if rule in ('virtual', 'advected', 'footprint'):
            _read_ocean_holes(g, self.plates, idx, claimed)
        elif rule != 'nearest':
            raise ValueError(f"claim_rule {rule!r}: 'nearest', 'virtual', 'advected', 'footprint' or 'coverage'")
        return idx, claimed


    def _sub_points(self):
        """Each world cell's nine sample points (its node and the points a third of the way to its eight neighbours),
        N x 9 x 3, as the 'overlap' read samples them."""
        g = self.g
        if not hasattr(self, '_overlap_sub'):
            nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
            sub = np.concatenate([g.xyz[:, None, :], g.xyz[:, None, :]+(g.xyz[nb]-g.xyz[:, None, :])/3.], 1)
            self._overlap_sub = sub/np.linalg.norm(sub, axis=2, keepdims=True)
        return self._overlap_sub


    def _coverage_claims(self, idx, claimed):
        """claim_rule 'coverage' (pass 141, journal 198): claims by the share of each world cell a plate covers.

        A plate's coverage of a cell is the mean, over the cell's nine sample points (`_sub_points`), of its mask's
        3 x 3 node mean (area-weighted, in the plate's own frame) at the sample point's nearest plate node: the mask
        smoothed once over the grid's own neighbourhood, so its edge sits between nodes instead of on their staircase.
        Without the smoothing the staircases of two plates sliding past each other leave whole cells covered by
        neither (journal 198). A cell is new crust (no claim) only where its total coverage is at most one half (more
        of it on no plate than on plates); it is contested (every plate covering at least half of it claims it: the
        overlap path) only where its total coverage is at least one and a half (more than half of it under two
        plates); otherwise the plate covering most of it owns it alone. A claimed cell reads its plate at the nearest
        sample node in the mask. Nearest-node claims alias along any boundary with tangential slip (journal 197: an
        oblique sliding boundary leaves 0.16-0.21 Mkm^2 of gaps and as much overlap per step at any slip); the
        coverage of complementary plates sums to about one wherever they slide. Computed only in the band of cells
        whose nearest-node claim is not one plate shared with all eight neighbours; elsewhere the claim stands."""
        g = self.g
        K = len(self.plates)
        nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
        n1 = claimed.sum(0)
        single = np.where(n1 == 1, np.argmax(claimed, 0), -1)
        band = (n1 != 1) | (single[nb] != single[:, None]).any(1)
        band |= band[nb].any(1)
        band |= band[nb].any(1)
        B = np.flatnonzero(band)
        if not B.size:
            return idx, claimed
        sub = self._sub_points()
        wa = np.concatenate([g.area[:, None], np.where(g.nbr >= 0, g.area[nb], 0.)], 1)   # the 3 x 3 node mean's weights
        near = claimed[:, B] | claimed[:, nb[B]].any(2)            # plates present in the cell's neighbourhood
        f = np.zeros((K, B.size))
        read = np.full((K, B.size), -1, np.int64)
        for k, pl in enumerate(self.plates):
            sel = np.flatnonzero(near[k])
            if not sel.size:
                continue
            cs = fields.nearest_nodes(g, sub[B[sel]].reshape(-1, 3)@pl.Q).reshape(sel.size, 9)
            hood = np.concatenate([cs[:, :, None], nb[cs]], 2)            # each sample node and its eight neighbours
            inh = pl.mask[hood]
            sm = (inh*wa[cs]).sum(2)/wa[cs].sum(2)                     # the mask's 3 x 3 mean at the sample node
            f[k, sel] = sm.mean(1)
            flat = inh.reshape(sel.size, -1)                           # read: the nearest sample node in the mask,
            pick = np.where(inh[:, :, 0].any(1), np.argmax(inh[:, :, 0], 1)*hood.shape[2], np.argmax(flat, 1))  # else a neighbour
            read[k, sel] = np.where(flat.any(1), hood.reshape(sel.size, -1)[np.arange(sel.size), pick], -1)
        S = f.sum(0)
        top = np.argmax(f, 0)
        cl = np.zeros((K, B.size), bool)
        con = S >= 1.5
        cl[:, con] = f[:, con] >= .5
        one = (S > .5) & ~(cl.sum(0) >= 2)
        cl[:, one] = False
        cl[top[one], np.flatnonzero(one)] = True
        claimed = claimed.copy()
        idx = idx.copy()
        claimed[:, B] = cl
        for k in range(K):
            m = cl[k] & (read[k] >= 0)
            idx[k, B[m]] = read[k, m]
        return idx, claimed


    def _score(self, cont, age, cont_share):
        """Overlap priority: continental crust (bigger continent first) beats ocean; younger ocean beats older."""
        return np.where(cont, 1e6+1e5*cont_share, -age)


    def _ocean_polarity(self, claimed, cont_k, age_k, nclaim, top):
        """Ocean-ocean overlaps: one subduction polarity per pair of plates, not per node. The plate whose crust along
        the contact is younger (lighter) overrides; the polarity is remembered while the pair stays in contact, as
        real subduction zones keep their polarity."""
        ocean_only = (nclaim >= 2) & ~(claimed & cont_k).any(0)
        if not ocean_only.any():
            self.polarity_now = {}
            return top
        pid = np.array([pl.id for pl in self.plates])
        pol = getattr(self, 'polarity', {})
        now = self.polarity_now = {}                     # this step's pairs (B-d2, trench_polarity 'pair'): (lo id, hi id) -> over
        cols = np.flatnonzero(ocean_only)
        cl = claimed[:, cols]
        K = len(self.plates)
        wins = np.zeros((K, cols.size), np.int32)
        for a in range(K):
            for b in range(a+1, K):
                both = cl[a] & cl[b]
                if not both.any():
                    continue
                key = (pid[a], pid[b])
                if key not in pol:
                    ya = age_k[a, cols[both]].mean(); yb = age_k[b, cols[both]].mean()
                    pol[key] = pid[a] if ya <= yb else pid[b]
                over = a if pol[key] == pid[a] else b
                now[(min(pid[a], pid[b]), max(pid[a], pid[b]))] = pol[key]
                if hasattr(self, '_contacts'):
                    # Keep the background pair vote outside the attached segment.
                    j = np.flatnonzero(both)
                    vote, weight = self._contacts.vote(cols[j], pid[a], pid[b], over == a)
                    wins[np.where(vote, a, b), j] += weight
                else:
                    wins[over] += both
        self.polarity = pol
        best = np.argmax(np.where(cl, wins, -1), 0)
        top = top.copy()
        top[cols] = best
        if hasattr(self, '_contacts'):
            self._contacts.retain(self, claimed, cont_k, nclaim, top)
        return top


    def compose_from_plates(self):
        """World fields from the plate rasters without moving anything (start, and after events)."""
        idx, claimed = self._claims()
        self._world_from(idx, claimed, record=False)


    def _world_from(self, idx, claimed, record=True):
        g, p = self.g, self.p
        if record and ocean_area.claim_rule(self) in ('advected', 'footprint'):
            departure, _, aliases = getattr(self, '_departure_domains', (self.owner, None, {}))
            _read_ocean_holes(g, self.plates, idx, claimed,
                              motion=(departure, aliases, ~self.world['cont'], p['dt_myr']))
            if hasattr(self, '_contacts'):
                self._contacts.cover(self, idx, claimed)
        cont_k = np.stack([pl.cont[idx[k]] for k, pl in enumerate(self.plates)])
        age_k = np.stack([self.t-pl.born[idx[k]] for k, pl in enumerate(self.plates)])
        share = np.array([(g.area*(pl.mask & pl.cont)).sum() for pl in self.plates])/g.area.sum()
        sc = np.where(claimed, self._score(cont_k, age_k, share[:, None]), -np.inf)
        nclaim = claimed.sum(0)
        top = np.argmax(sc, 0)
        top = self._ocean_polarity(claimed, cont_k, age_k, nclaim, top)
        gap = nclaim == 0
        # gaps join the nearest plate (ridge); label by slot
        slot, _ = fill_label_gaps(np.where(gap, -1, top).astype(np.int64), g.nbr, g.dist)
        pid = np.array([pl.id for pl in self.plates])
        self.owner_slot = slot
        self.owner = pid[slot]
        if p['compose_map'] == 'matched':
            self._match_reads(idx, slot, gap)
        elif p['compose_map'] != 'nearest':
            raise ValueError(f"compose_map {p['compose_map']!r}: 'nearest' or 'matched'")
        # Match the plate raster's scalar promotion at gaps before widening to world precision.
        thick_dtype = np.result_type(self.plates[0].thick.dtype, p['ocean_thick_m'])
        born_dtype = np.result_type(self.plates[0].born.dtype, self.t)
        wthick = np.full(g.size, thick_dtype.type(p['ocean_thick_m']), dtype=np.float64)
        wborn = np.full(g.size, born_dtype.type(self.t), dtype=np.float64)
        wcont = np.zeros(g.size, bool)
        worog = np.full(g.size, np.nan)
        wsed = np.zeros(g.size)
        wtherm = np.full(g.size, np.nan)
        wrock = np.zeros(g.size)
        wcold = np.zeros(g.size)
        for k, pl in enumerate(self.plates):
            ws = np.flatnonzero((slot == k) & ~gap)
            js = idx[k, ws]
            wcont[ws] = pl.cont[js]
            wthick[ws] = pl.thick[js]
            wborn[ws] = pl.born[js]
            worog[ws] = pl.orog[js]
            wsed[ws] = pl.sed[js]
            wtherm[ws] = pl.therm[js]
            wrock[ws] = pl.rock[js]
            wcold[ws] = pl.cold[js]
        if p['therm_read'] not in ('remap', 'nearest'):
            raise ValueError(f"therm_read {p['therm_read']!r}: 'remap' or 'nearest'")
        if p['remap_rule'] in ('tent', 'overlap'):        # pass 108: interpolated / overlap read (see PARAMS)
            wthick, wsed, wrock, wborn, wtherm = self._tent_gather(idx, slot, gap, wthick, wsed, wrock, wborn, wtherm)
        elif p['remap_rule'] != 'nearest':
            raise ValueError(f"remap_rule {p['remap_rule']!r}: 'nearest', 'tent' or 'overlap'")
        wrock = np.clip(wrock, 0., np.maximum(wsed, 0.))         # sediment_rock: never more rock than sediment
        if p['flow_geotherm'] == 'transient':
            if p['remap_rule'] in ('tent', 'overlap'):    # read as the thickness is, by the composition's weights
                for k, pl in enumerate(self.plates):
                    ws, cs, wt = self._tent[k]
                    if ws.size:
                        wcold[ws] = (pl.cold[cs].astype(np.float64)*wt).sum(1)
            wcold = np.where(wcont, np.clip(wcold, 0., wthick), 0.)
        elif p['flow_geotherm'] != 'steady':
            raise ValueError(f"flow_geotherm {p['flow_geotherm']!r}: 'steady' or 'transient'")
        self.new_crust = gap
        self.world = {'cont': wcont, 'thick': wthick, 'born': wborn, 'orog': worog, 'sed': wsed, 'therm': wtherm, 'rock': wrock,
                      'cold': wcold}
        if p['arc_load_rule'] == 'carry':
            load = np.zeros(g.size)
            for k, pl in enumerate(self.plates):
                ws, cs, wt = self._tent[k]
                load[ws] = (pl.arc_load[cs]*wt).sum(1)
            self.world['arc_load'] = np.where(wcont, np.clip(load, 0., wthick), 0.)
        self.therm_changed = np.zeros(g.size, bool)      # C: world nodes whose thermal age changed this step


    def _tent_weights(self, pl, ws, j0):
        """remap_rule 'tent' (pass 108, see PARAMS): for world nodes ws read from plate pl at nearest plate nodes j0, the
        candidate plate nodes (j0 and its eight neighbours, live and of j0's crust type; n x 9, invalid entries j0) and
        their normalised weights."""
        g = self.g
        if not hasattr(self, '_tent_h0'):
            ax = g.axis & (g.nbr >= 0)
            self._tent_h0 = np.where(ax, g.dist, np.inf).min(1)
        nb = g.nbr[j0]
        cand = np.concatenate([j0[:, None], nb], 1)
        ok = cand >= 0
        cs = np.where(ok, cand, j0[:, None])
        ok &= pl.mask[cs] & (pl.cont[cs] == pl.cont[j0][:, None])
        q = g.xyz[ws]@pl.Q                                # world positions in the plate's frame (as _claims)
        d = 2*np.arcsin(np.minimum(np.linalg.norm(g.xyz[cs]-q[:, None, :], axis=2)/2, 1.))*g.radius   # arc, as g.dist
        ell = np.concatenate([self._tent_h0[j0][:, None], np.where(nb >= 0, g.dist[j0], np.inf)], 1)
        wt = np.where(ok, np.clip(1.-d/ell, 0., None), 0.)
        wt[:, 0] = np.maximum(wt[:, 0], 1e-12)            # the nearest node always carries some weight
        wt /= wt.sum(1, keepdims=True)
        return np.where(ok, cs, j0[:, None]), wt


    def _overlap_weights(self, pl, ws, j0):
        """remap_rule 'overlap' (pass 108, see PARAMS): each world cell sampled at nine points (its node and the points a
        third of the way to its eight neighbours), each point read from the plate node nearest it in the plate's frame
        (live and of j0's crust type, else j0); weight 1/9 per point: the cell's overlap with the plate cells."""
        g = self.g
        q = self._sub_points()[ws].reshape(-1, 3)@pl.Q
        cs = fields.nearest_nodes(g, q).reshape(ws.size, 9)
        ok = pl.mask[cs] & (pl.cont[cs] == pl.cont[j0][:, None])
        cs = np.where(ok, cs, j0[:, None])
        return cs, np.full(cs.shape, 1./9.)


    def _tent_gather(self, idx, slot, gap, wthick, wsed, wrock, wborn, wtherm):
        """remap_rule 'tent': the world fields interpolated from each owner's plate raster; the weights are kept for the
        return transfer (self._tent[k] = (world nodes, candidates, weights))."""
        out = [v.copy() for v in (wthick, wsed, wrock, wborn, wtherm)]
        self._tent = {}
        self._tent_type = {}
        for k, pl in enumerate(self.plates):
            ws = np.flatnonzero((slot == k) & ~gap)
            if not ws.size:
                self._tent[k] = (ws, np.zeros((0, 9), np.int64), np.zeros((0, 9)))
                self._tent_type[k] = np.zeros(0, bool)
                continue
            weights = self._overlap_weights if self.p['remap_rule'] == 'overlap' else self._tent_weights
            cs, wt = weights(pl, ws, idx[k, ws])
            self._tent[k] = (ws, cs, wt)
            self._tent_type[k] = pl.cont[idx[k, ws]].copy()   # the crust type each world node read (its candidates')
            for o, src in zip(out[:4], (pl.thick, pl.sed, pl.rock, pl.born)):
                o[ws] = (src[cs].astype(np.float64)*wt).sum(1)
            if self.p['therm_read'] == 'nearest':        # pass 114: the nearest node's age, as the input wtherm
                continue
            th = pl.therm[cs].astype(np.float64)
            fin = np.isfinite(th)
            wf = np.where(fin, wt, 0.)
            sw = wf.sum(1)
            use = np.isfinite(th[:, 0]) & (sw > 0)        # the nearest node's validity decides; finite neighbours only
            out[4][ws[use]] = (np.where(fin, th, 0.)*wf).sum(1)[use]/sw[use]
        return tuple(out)


    def _tent_return_geometry(self, k, pl, wn, own):
        """Contributor weights and reached plate nodes shared by the materials in one raster update."""
        ws, cs, f = self._tent[k]
        take = pl.mask
        fl = f*take[cs]
        sf = fl.sum(1)
        has = sf > 0
        fl = fl/np.where(has, sf, 1.)[:, None]
        wt = fl*self.g.area[ws][:, None] if self.p['remap_rule'] == 'overlap' else fl
        W = np.bincount(cs.ravel(), weights=wt.ravel(), minlength=self.g.size)
        reach = take & (W > 0)
        live = take & own & ~self.new_crust[wn]
        rest = live & (W <= 0) & (self.world['cont'][wn] == pl.cont)
        J = np.flatnonzero(reach | rest)
        r = reach[J]
        return fl, wt, has, J, r, np.where(r, W[J], 1.)


    def _tent_return(self, k, pl, wn, d, name, geometry):
        """remap_rule 'tent' / 'overlap': the per-area increment d (world) as per-area increments on plate pl's nodes, by
        the composition's weights (pass 112, journal 153: the material-aware return).

        A cell's increment goes to the plate nodes it read (its contributors), owned or not, as under 'nearest' (where
        the read nodes take the increments): a node the world shows is the material the world changed. Each increment is
        split into its gain and its loss before it is mixed, so a cut next to a fill cannot cancel and then be amplified (pass 109). Gains go
        back by the weights (each plate node the weighted mean of the gains over it). A cell's loss is debited from its
        contributors in proportion to weight x the material each has above its floor (`_return_floor`: oceanic
        thickness keeps its basement, `ocean_thick_m`, the floor the forearc cut respects; everything else 0), at most
        all of that material, so a contributor with nothing above its floor takes nothing (pass 111: the cut on a cell
        mixing an arc and basement went onto the basement). A live owned node no weight reaches takes the world node
        over it where the crust type agrees, its loss cut to its own material. Then each plate's gains and its losses,
        per crust type (world nodes typed by the crust they read), are closed to what its nodes can take by
        rescaling only the nodes that took that sign. When rescaling the fractional cut would exhaust previously
        surviving continental crust, scale its finite strain instead (pass 174). No uniform correction moves untouched
        nodes (pass 109's did: journal 151 sec. 3). Booked, never spread: a
        cell's gain with no contributor (erosion_totals['return_unplaced_<name>_m3'], m^3), and a loss beyond its
        contributors' material or beyond a node's after the rescaling (['return_shortfall_<name>_m3'], loss not
        removed). (Pass 112's first version gave increments only to owned contributors and closed the whole world
        volume: a cell's gain on a hidden node, divided by the denormal gains of the two owned nodes of its type, made the
        factor infinite, Transfer Sweep seed 1004 at -134 Myr; renormalised over owned contributors, 90% of the loss it
        then booked was on cells whose contributors were all hidden or over new crust: journal 153.) Returns (plate
        nodes, increments)."""
        g = self.g
        a = g.area
        ws, cs, _ = self._tent[k]
        wtype = self._tent_type[k]
        fl, wt, has, J, r, WJ = geometry
        avail = np.maximum(self._return_cur(pl, name).astype(np.float64)-self._return_floor(pl, name), 0.)
        dw = d[ws]
        gain, loss = np.maximum(dw, 0.), np.minimum(dw, 0.)
        ebar = (fl*avail[cs]).sum(1)                      # each cell's material above the floor
        ok = has & (ebar > 0)
        lw = np.where(ok, np.maximum(loss/np.where(ok, ebar, 1.), -1.), 0.)   # loss per unit of material, >= -1
        Lg = np.where(has, gain, 0.)                      # what the contributors can take
        Ll = lw*ebar
        Sp = np.bincount(cs.ravel(), weights=(wt*gain[:, None]).ravel(), minlength=g.size)
        Sm = np.bincount(cs.ravel(), weights=(wt*lw[:, None]).ravel(), minlength=g.size)
        eJ = avail[J]
        dp = np.where(r, Sp[J]/WJ, np.maximum(d[wn[J]], 0.))
        dm = np.where(r, eJ*Sm[J]/WJ, np.maximum(np.minimum(d[wn[J]], 0.), -eJ))
        aJ = a[J]
        aw = a[ws]
        moved = short = unplaced = 0.
        for typ in (True, False):                         # each crust type, gains and losses each closed on their own
            mj = pl.cont[J] == typ
            mw = wtype == typ
            Vp, Vm = float((aw[mw]*gain[mw]).sum()), float((aw[mw]*loss[mw]).sum())
            Lp, Lm = float((aw[mw]*Lg[mw]).sum()), float((aw[mw]*Ll[mw]).sum())
            Pp, Pm = float((aJ[mj]*dp[mj]).sum()), float((aJ[mj]*dm[mj]).sum())
            fp = Lp/Pp if Pp > 0 else np.inf
            if np.isfinite(fp):
                moved += abs(Lp-Pp)
                dp[mj] *= fp
                unplaced += Vp-Lp
            else:
                dp[mj] = 0.
                unplaced += Vp
            fm = Lm/Pm if Pm < 0 else np.inf
            if np.isfinite(fm):
                moved += abs(Lm-Pm)
                want = dm[mj]*fm
                available = eJ[mj]
                got = np.maximum(want, -available)
                if (name == 'thick' and typ and fm > 1 and
                        np.any((dm[mj] > -available) & (want <= -available))):
                    debit = _strain_debit(available, -dm[mj], aJ[mj], -Lm)
                    if debit is not None:
                        got = -debit
                short += max(float((aJ[mj]*(got-want)).sum()), 0.)+(Lm-Vm)
                dm[mj] = got
            else:
                dm[mj] = 0.
                short -= Vm
        ET = self.erosion_totals
        for key, v in ((f'return_rescaled_{name}_m3', moved), (f'return_shortfall_{name}_m3', short),
                       (f'return_unplaced_{name}_m3', unplaced)):
            ET[key] = ET.get(key, 0.)+v
        return J, dp+dm


    def _return_cur(self, pl, name):
        return getattr(pl, name)


    def _return_floor(self, pl, name):
        """The level a return's loss may not take a plate node below: oceanic crust keeps its basement (the forearc cut
        and the shelf never remove it), all else may go to zero."""
        if name == 'thick':
            return np.where(pl.cont, 0., float(self.p['ocean_thick_m']))
        return 0.


    def _match_reads(self, idx, slot, gap):
        """compose_map 'matched' (pass 107, see PARAMS): in place on idx, after ownership. Where world nodes of one
        plate read the same plate node, the nearest keeps it and each other reads the nearest live node of that plate
        within two rings of the shared node that no world node of the plate reads (four passes; a world node with no
        such node keeps the shared one)."""
        g = self.g
        for k, pl in enumerate(self.plates):
            ws = np.flatnonzero((slot == k) & ~gap)
            if ws.size == 0:
                continue
            loc = g.xyz[ws]@pl.Q                          # world nodes in the plate's frame
            for _ in range(4):
                js = idx[k, ws]
                d = ((loc-g.xyz[js])**2).sum(1)
                order = np.lexsort((d, js))
                first = np.ones(order.size, bool)
                first[1:] = js[order][1:] != js[order][:-1]
                dsp = order[~first]                       # positions in ws of displaced readers
                if dsp.size == 0:
                    break
                read = np.zeros(g.size, bool); read[js] = True
                n1 = g.nbr[js[dsp]]                       # the shared node's two rings
                n2 = g.nbr[np.where(n1 >= 0, n1, js[dsp][:, None])].reshape(dsp.size, -1)
                cand = np.concatenate([n1, n2], 1)
                ok = cand >= 0
                cs = np.where(ok, cand, 0)
                free = ok & pl.mask[cs] & ~read[cs]
                dc = np.where(free, ((g.xyz[cs]-loc[dsp][:, None, :])**2).sum(-1), np.inf)
                b = np.argmin(dc, 1)
                r = np.arange(dsp.size)
                has = np.isfinite(dc[r, b])
                if not has.any():
                    break
                dsp, ch, dd = dsp[has], cs[r, b][has], dc[r, b][has]
                o2 = np.lexsort((dd, ch))                 # one reader per freed node: the nearest
                f2 = np.ones(o2.size, bool)
                f2[1:] = ch[o2][1:] != ch[o2][:-1]
                take = o2[f2]
                idx[k, ws[dsp[take]]] = ch[take]


    def _spread_collision(self, dVc):
        """collision_spread 'earth' (see PARAMS): each receiving world node's collision volume (m^3) goes to the
        continental nodes of its own plate whose nearest receiving node it is, weighted by area x Earth's thickening
        kernel at their distance from it (graph distance through that plate's continental crust). Volume conserved;
        a receiving node with no such node keeps its volume."""
        g, w = self.g, self.world
        src = dVc > 0
        recv = w['cont'] | src
        ok = g.nbr >= 0
        nb = np.where(ok, g.nbr, 0)
        same = ok & recv[:, None] & recv[nb] & (self.owner[:, None] == self.owner[nb])
        cost = np.where(same, g.dist, 1e30)
        lab, d = nearest_label(np.where(src, np.arange(g.size), -1).astype(np.int64), g.nbr, cost)
        wt = np.where(recv & (lab >= 0) & (d < 1e29), g.area*collision_kernel(d), 0.)
        use = wt > 0
        W = np.bincount(lab[use], weights=wt[use], minlength=g.size)
        out = np.zeros(g.size)
        has = src & (W > 0)
        sel = use & has[np.where(lab >= 0, lab, 0)]
        np.add.at(out, np.flatnonzero(sel), dVc[lab[sel]]*wt[sel]/W[lab[sel]])
        out[src & ~has] += dVc[src & ~has]
        self.erosion_totals['collision_spread_m3'] = self.erosion_totals.get('collision_spread_m3', 0.)+float(
            np.abs(out-dVc).sum()/2)
        return out


    def _return_pairs(self, pl, wn, own, ws, js, nread):
        """return_transfer 'conservative' / 'matched' (pass 107, see PARAMS): the plate nodes J that take a world
        increment this step and the world node wJ each takes it from (each plate node once).

        'conservative': every live plate node the plate still owns (not this step's new crust), from the world node over
        it (wn, the forward map). 'matched': each plate node a world node reads keeps the increment of its reader (the
        nearest reader to it when several read it), so the world node finds its own change on the material it read; the
        live owned nodes no world node reads take the increment of a reader displaced that way (the nearest among the
        world node over them and its eight neighbours), or else of the world node over them."""
        g = self.g
        live = np.flatnonzero(pl.mask & own & ~self.new_crust[wn])
        if self.p['return_transfer'] == 'conservative':
            return live, wn[live]
        if ws.size == 0:
            return live, wn[live]
        loc = g.xyz@pl.Q.T                               # plate nodes' world positions
        d = np.einsum('ij,ij->i', g.xyz[ws]-loc[js], g.xyz[ws]-loc[js])
        order = np.lexsort((d, js))                      # by plate node, nearest reader first
        first = np.ones(order.size, bool)
        first[1:] = js[order][1:] != js[order][:-1]
        prim = order[first]                              # one reader per read plate node
        disp = np.zeros(g.size, bool)
        disp[ws[order[~first]]] = True                   # readers displaced from a shared plate node
        un = live[nread[live] == 0]
        src = wn[un]
        if un.size and disp.any():
            cand = np.concatenate([src[:, None], g.nbr[src]], 1)
            ok = cand >= 0
            cs = np.where(ok, cand, 0)
            dc = ((g.xyz[cs]-loc[un][:, None, :])**2).sum(-1)
            dc = np.where(ok & disp[cs], dc, np.inf)
            b = np.argmin(dc, 1)
            has = np.isfinite(dc[np.arange(un.size), b])
            src = np.where(has, cs[np.arange(un.size), b], src)
        return np.concatenate([js[prim], un]), np.concatenate([ws[prim], src])


    def _conserved(self, dj, aj, dw, aw, name):
        """return_transfer 'conservative': per-area increments dj on plate nodes of area aj (read from the world node
        over each) rescaled so that their gains and their losses each carry the world volume of the nodes the plate
        owns (dw on areas aw). A part the plate nodes do not see at all (no gain where the world has one) is spread
        uniformly by area. The rescaling's volume is recorded in erosion_totals['return_rescaled_<name>_m3']."""
        dj = np.asarray(dj, np.float64)
        dw = np.asarray(dw, np.float64)
        out = dj.copy()
        rest = 0.
        for sg in (1., -1.):
            mj = sg*dj > 0
            Pj = float((aj*dj)[mj].sum())
            Pw = float((aw*dw)[sg*dw > 0].sum())
            if Pj != 0.:
                out[mj] = dj[mj]*(Pw/Pj)
            else:
                rest += Pw
        if rest != 0.:
            out += rest/aj.sum()
        ET = self.erosion_totals
        key = f'return_rescaled_{name}_m3'
        ET[key] = ET.get(key, 0.)+float((np.abs(out-dj)*aj).sum())
        return out


    def _forward_nodes(self, pl):
        """World node nearest to each of plate pl's nodes (the forward map, plate node j -> world node nearest Q j). A
        pure function of the rotation, so it is kept for the step by the rotation's bytes (journal 154: _opened_area,
        _update_rasters and a split read the same map); the array is read-only."""
        cache = self.__dict__.setdefault('_forward_cache', {})
        key = pl.Q.tobytes()
        wn = cache.get(key)
        if wn is None:
            wn = fields.nearest_nodes(self.g, self.g.xyz@pl.Q.T)
            wn.flags.writeable = False
            cache[key] = wn
        return wn


    def _read_by_own(self, k, idx):
        """Plate k's nodes that a world node k owns read this step (the 'overlap' / 'tent' contributors, else the
        nearest node): under claim_rule 'coverage' such a node is not hidden. The forward map (plate node -> nearest
        world node) and the backward map (world node -> nearest plate node) of a rotated grid differ, so a node can
        land on the other plate's world node while its own plate still reads it (journal 197: co-rotating plates
        consumed 1,600-7,700 km^2 per step at their boundary)."""
        g = self.g
        out = np.zeros(g.size, bool)
        tent = getattr(self, '_tent', None)
        if self.p['remap_rule'] in ('tent', 'overlap') and tent is not None and k in tent:
            ws, cs, wt = tent[k]
            out[cs[wt > 0]] = True
        else:
            ws = np.flatnonzero((self.owner_slot == k) & ~self.new_crust)
            out[idx[k, ws]] = True
        return out


    def _update_rasters(self, dthick, idx, dsed=None, drock=None, dcold=None, darc=None):
        """Update every plate raster after a step.

        Ownership: forward lookup (plate node j -> world node). Overlapped crust stays hidden for hidden_steps before
        it is consumed (subducted ocean, or continental crust whose volume is added to the overriding continent:
        collision). Thickness changes go to the plate nodes the world actually reads (backward samples), so every
        change feeds back: diffusion increments (per area) are averaged over the world nodes reading a plate node;
        collision volume is added as volume. Plate nodes the world does not read keep their values.

        return_transfer 'conservative' (pass 107, see PARAMS): the per-area increments (thickness, sediment, rock),
        orogeny marks, thermal-age changes and arcs turned continental go instead to every live plate node the plate
        still owns, from the world node over it (the forward map), with each plate's gains and losses rescaled to the
        world volume of the nodes it owns; collision volume and new crust as above."""
        g, w, p = self.g, self.world, self.p
        if p['return_transfer'] not in ('read', 'conservative', 'matched', 'state'):
            raise ValueError(f"return_transfer {p['return_transfer']!r}: 'read', 'conservative', 'matched' or 'state'")
        tent = p['remap_rule'] in ('tent', 'overlap')
        if tent and p['return_transfer'] != 'read':
            raise ValueError(f"remap_rule {p['remap_rule']!r} needs return_transfer 'read'")
        a = g.area
        wns, owns, consumed, booked = [], [], [], []
        dVc = np.zeros(g.size)                          # collision volume arriving at world nodes (m^3)
        collided = np.zeros(g.size, bool)
        subducted = np.zeros(g.size, bool)
        rule = ocean_area.claim_rule(self)
        if rule == 'footprint':
            omega = np.array([pl.axis*pl.speed for pl in self.plates])
        for k, pl in enumerate(self.plates):            # pass 1: hidden / consumed crust
            wn = self._forward_nodes(pl)
            slots = self.owner_slot[wn]
            own = slots == k
            hidden = pl.mask & ~own
            if rule == 'footprint':
                ocean_area.exclude_corotation(pl, hidden, slots, omega)
            if rule == 'coverage':                       # pass 141: hidden only if no world node it owns read it
                hidden &= ~self._read_by_own(k, idx)
                # pass 142 (journal 199): and continent only under continent. A cell partly under two plates goes to
                # the plate covering most of it, not by the overlap score, so an ocean advancing under a margin owned
                # its edge cells and the margin's continental nodes were consumed as if subducted (cont_subducted
                # -0.42 km^3/yr against -0.01 under 'nearest'). Continent beats ocean, as in _score: such a node stays
                # on its plate, unread, until its plate covers the cell again
                hidden &= ~(pl.cont & ~w['cont'][wn])
            pl.under[own] = 0
            pl.under[hidden] += 1
            gone = hidden & (pl.under > p['hidden_steps'])
            if p.get('isolated_hidden', 'consume') == 'keep' and gone.any():
                # pass 126 (journal 179): a node due for consumption whose every raster neighbour is set and stays set is
                # kept (plate_holes would refill it from a neighbour at once: consume-then-refill counted its crust twice)
                nb = g.nbr
                ok = nb >= 0
                stay = pl.mask & ~gone
                gone = gone & ~np.where(ok, stay[np.where(ok, nb, 0)], True).all(1)
            if self.mantle is not None and p['flow_power'] == 'physical':
                slab_supply.collect(self, pl, wn, hidden, gone)
            cc = gone & pl.cont & w['cont'][wn]
            np.add.at(dVc, wn[cc], pl.thick[cc].astype(np.float64)*a[cc])
            collided[wn[cc]] = True
            SL = self.sed_ledger
            if p['continental_sediment']:                # its sediment is folded into the receiving belt's crust
                np.add.at(dVc, wn[cc], pl.sed[cc].astype(np.float64)*a[cc])
                self.erosion_totals['collision_sediment_to_crust_m3'] = self.erosion_totals.get(
                    'collision_sediment_to_crust_m3', 0.)+float((pl.sed[cc]*a[cc]).sum())
            SL['collision_out'] -= float((pl.sed[cc]*a[cc]).sum())
            SL['cont_subducted'] -= float((pl.sed[gone & pl.cont & ~w['cont'][wn]]*a[gone & pl.cont & ~w['cont'][wn]]).sum())
            subducted[wn[gone & ~pl.cont]] = True
            if p['trench_flux'] == 'consumed':           # B-d2: the oceanic area consumed feeds next step's trench fluxes
                if getattr(self, 'consumed_pending', None) is None:
                    self.consumed_pending = np.zeros(g.size)
                oc_all = gone & ~pl.cont
                debit = pl.ocean_m2 if rule == 'footprint' else a
                np.add.at(self.consumed_pending, wn[oc_all], debit[oc_all])
            if p['arc_accretion']:                        # B-d: buoyant arc crust docks on the overriding plate
                oc = gone & ~pl.cont & (pl.thick > p['ocean_thick_m'])
                ex = pl.thick[oc].astype(np.float64)-p['ocean_thick_m']
                acc = np.where(pl.thick[oc] >= p['arc_buoyant_thick_m'], ex, np.minimum(ex, p['arc_accrete_upper_m']))
                on_c = w['cont'][wn[oc]]
                np.add.at(dVc, wn[oc][on_c], (acc*a[oc])[on_c])  # on continental crust: collision volume, as now
                # on an oceanic overriding plate the docked crust joins that plate's arc: it is spread next step over
                # the arc band (arc_d0_km +- arc_sigma_km) of the nearest overriding trench node, volume conserved
                # (placed on the single receiving node it made one-node spikes that turned continental as specks)
                if not hasattr(self, 'dock_pending'):
                    self.dock_pending = np.zeros(g.size)
                np.add.at(self.dock_pending, wn[oc][~on_c], (acc*a[oc])[~on_c])
                if getattr(self, 'dock_area_pending', None) is None:   # the area it docks with (dock_spread 'area')
                    self.dock_area_pending = np.zeros(g.size)
                np.add.at(self.dock_area_pending, wn[oc][~on_c], a[oc][~on_c])
                collided[wn[oc][on_c]] = True
                ET = self.erosion_totals
                ET['arc_accreted_m3'] = ET.get('arc_accreted_m3', 0.)+float((acc*a[oc]).sum())
                ET['arc_accreted_on_continent_m3'] = ET.get('arc_accreted_on_continent_m3', 0.)+float((acc*a[oc])[on_c].sum())
            sg = gone & ~pl.cont & (pl.sed > 0)          # trench sediment: part is scraped onto the overriding plate
            np.add.at(dVc, wn[sg], p['sediment_accretion']*pl.sed[sg].astype(np.float64)*a[sg])
            self.erosion_totals['sediment_accreted_m3'] = self.erosion_totals.get('sediment_accreted_m3', 0.)+float(
                (p['sediment_accretion']*pl.sed[sg]*a[sg]).sum())
            self.erosion_totals['sediment_subducted_m3'] = self.erosion_totals.get('sediment_subducted_m3', 0.)+float(
                ((1-p['sediment_accretion'])*pl.sed[sg]*a[sg]).sum())
            L = self.ledger
            L['collision_out'] -= float((pl.thick[cc]*a[cc]).sum())
            lost = gone & pl.cont & ~w['cont'][wn]
            self.area_ledger['collision'] -= float(a[cc].sum())
            self.area_ledger['subduction'] -= float(a[lost].sum())
            L['cont_subducted'] -= float((pl.thick[lost]*a[lost]).sum())
            wns.append(wn); owns.append(own); consumed.append(gone)
            g1 = gone & pl.cont                          # booked above at their values now (pass 2 may still change them)
            booked.append((cc, np.where(g1, pl.thick, 0.).astype(np.float64), np.where(g1, pl.sed, 0.).astype(np.float64)))
        self.collided, self.subducted = collided, subducted
        if p['collision_spread'] == 'earth' and dVc.any():
            dVc = self._spread_collision(dVc)
        elif p['collision_spread'] not in ('node', 'earth'):
            raise ValueError(f"collision_spread {p['collision_spread']!r}: 'node' or 'earth'")
        if hasattr(self, 'tectonic'):
            self.tectonic = self.tectonic+dVc/a          # collision volume, as thickness at the receiving world node
        marked = collided | self._orogen_marks()
        self.orogen_marked = marked
        w['orog'] = np.where(marked, self.t, w['orog'])
        thick_l = np.zeros(g.size, bool)
        if p['collision_lithosphere'] == 'thicken' and p['lithosphere'] == 'thermal_age':
            # C, pure shear (journal 101): the mantle lithosphere thickens with the crust that collision thickens,
            # L -> L (T + dT) / T, the mirror of the stretching rule; no reset at collision contacts
            w['therm'], thick_l = thickened_therm(w['therm'], w['thick'], np.where(w['cont'], dVc/a, 0.), self.t, p)
        elif p['collision_lithosphere'] not in ('reset', 'thicken', 'material'):
            raise ValueError(f"collision_lithosphere {p['collision_lithosphere']!r}: 'reset', 'thicken' or 'material'")
        reset = self._thermal_resets(collided)           # C: collision contacts ('reset') and continental arcs
        w['therm'][reset] = self.t
        tchg = self.therm_changed | reset | thick_l
        for k, pl in enumerate(self.plates):            # pass 2: ownership, new crust, thickness changes
            wn, own, gone = wns[k], owns[k], consumed[k]
            # Only nearest fills a staircase with independent copies of
            # ocean already covered by a neighbouring node. The other
            # policies activate permanent sites only over new crust.
            opened = self.new_crust[wn]
            if rule == 'nearest':
                opened |= ~w['cont'][wn]
            new = own & ~pl.mask & opened
            ws = np.flatnonzero((self.owner_slot == k) & ~self.new_crust)   # world nodes read from this plate
            js = idx[k, ws]
            nread = np.bincount(js, minlength=g.size)
            read = nread > 0
            before_v = float((pl.thick*a*(pl.mask & pl.cont)).sum())
            vs = self._plate_cont_sed(pl)
            # return_transfer 'conservative' / 'matched': plate nodes J and the world node wJ whose increment each takes
            J, wJ = (self._return_pairs(pl, wn, own, ws, js, nread) if p['return_transfer'] in ('conservative', 'matched')
                     else (None, None))
            cons = J is not None and J.size > 0
            if cons:
                d_vol = np.bincount(js, weights=dVc[ws], minlength=g.size)/a    # collision volume as 'read'
                pl.thick[read] += d_vol[read].astype(np.float32)
                pl.thick[J] += self._conserved(dthick[wJ], a[J], dthick[ws], a[ws], 'thick').astype(np.float32)
                if dsed is not None:
                    s1 = pl.sed[J]+self._conserved(dsed[wJ], a[J], dsed[ws], a[ws], 'sed')
                    self.erosion_totals['return_sed_clamped_m3'] = self.erosion_totals.get('return_sed_clamped_m3', 0.)+float(
                        (np.maximum(-s1, 0.)*a[J]).sum())
                    pl.sed[J] = np.maximum(s1, 0).astype(np.float32)
                if drock is not None:
                    pl.rock[J] = np.clip(pl.rock[J]+self._conserved(drock[wJ], a[J], drock[ws], a[ws], 'rock'), 0.,
                                         pl.sed[J]).astype(np.float32)
                if dcold is not None:                       # flow_geotherm 'transient': collision volume arrives cold
                    pl.cold[read] += d_vol[read].astype(np.float32)
                    pl.cold[J] += self._conserved(dcold[wJ], a[J], dcold[ws], a[ws], 'cold').astype(np.float32)
            elif tent:                                  # remap_rule 'tent': the composition's weights, conserved
                d_vol = np.bincount(js, weights=dVc[ws], minlength=g.size)/a    # collision volume as 'read'
                pl.thick[read] += d_vol[read].astype(np.float32)
                geometry = self._tent_return_geometry(k, pl, wn, own)
                Jt, dt_ = self._tent_return(k, pl, wn, dthick, 'thick', geometry)
                t1 = pl.thick[Jt]+dt_                     # a node the area-mean view hides can be thinned below zero
                self.erosion_totals['return_thick_clamped_m3'] = self.erosion_totals.get('return_thick_clamped_m3', 0.)+float(
                    (np.maximum(-t1, 0.)*a[Jt]).sum())     # (pass 109): clamped at zero like the sediment, booked
                pl.thick[Jt] = np.maximum(t1, 0.).astype(np.float32)
                if dsed is not None:
                    Js, ds_ = self._tent_return(k, pl, wn, dsed, 'sed', geometry)
                    s1 = pl.sed[Js]+ds_
                    self.erosion_totals['return_sed_clamped_m3'] = self.erosion_totals.get('return_sed_clamped_m3', 0.)+float(
                        (np.maximum(-s1, 0.)*a[Js]).sum())
                    pl.sed[Js] = np.maximum(s1, 0).astype(np.float32)
                if drock is not None:
                    Jr, dr_ = self._tent_return(k, pl, wn, drock, 'rock', geometry)
                    pl.rock[Jr] = np.clip(pl.rock[Jr]+dr_, 0., pl.sed[Jr]).astype(np.float32)
                if dcold is not None:                       # flow_geotherm 'transient': collision volume arrives cold
                    pl.cold[read] += d_vol[read].astype(np.float32)
                    Jc, dc_ = self._tent_return(k, pl, wn, dcold, 'cold', geometry)
                    pl.cold[Jc] = (pl.cold[Jc]+dc_).astype(np.float32)
                if darc is not None and np.any(darc[ws]):
                    Ja, da = self._tent_return(k, pl, wn, darc, 'arc_load', geometry)
                    pl.arc_load[Ja] = np.maximum(pl.arc_load[Ja]+da, 0.)
            else:
                d_int = np.bincount(js, weights=dthick[ws], minlength=g.size)/np.maximum(nread, 1)
                d_vol = np.bincount(js, weights=dVc[ws], minlength=g.size)/a
                pl.thick[read] += (d_int[read]+d_vol[read]).astype(np.float32)
                if dsed is not None:
                    d_sed = np.bincount(js, weights=dsed[ws], minlength=g.size)/np.maximum(nread, 1)
                    pl.sed[read] = np.maximum(pl.sed[read]+d_sed[read], 0).astype(np.float32)
                if drock is not None:                       # sediment_rock: the rock layer's change, as the sediment's
                    d_rk = np.bincount(js, weights=drock[ws], minlength=g.size)/np.maximum(nread, 1)
                    pl.rock[read] = np.clip(pl.rock[read]+d_rk[read], 0., pl.sed[read]).astype(np.float32)
                if dcold is not None:
                    d_cd = np.bincount(js, weights=dcold[ws], minlength=g.size)/np.maximum(nread, 1)
                    pl.cold[read] += (d_cd[read]+d_vol[read]).astype(np.float32)
            self.ledger['increments'] += float((pl.thick*a*(pl.mask & pl.cont)).sum())-before_v
            vs1 = self._plate_cont_sed(pl)
            self.sed_ledger['increments'] += vs1-vs
            if p['return_transfer'] == 'state':
                # 'state': the live owned nodes no world node read take the world's end state at the node over them
                # (the surface the world showed there), where the crust type agrees; booked as 'return_state'
                un = np.flatnonzero(pl.mask & own & ~self.new_crust[wn] & (nread == 0))
                un = un[pl.cont[un] == w['cont'][wn[un]]]
                if un.size:
                    wu = wn[un]
                    v0 = float((pl.thick*a*(pl.mask & pl.cont)).sum())
                    pl.thick[un] = w['thick'][wu]
                    pl.sed[un] = np.maximum(w['sed'][wu], 0.)
                    pl.rock[un] = np.clip(w['rock'][wu], 0., pl.sed[un])
                    pl.cold[un] = w['cold'][wu]
                    pl.therm[un] = w['therm'][wu]
                    pl.orog[un] = w['orog'][wu]
                    self.ledger['return_state'] = self.ledger.get('return_state', 0.)+float(
                        (pl.thick*a*(pl.mask & pl.cont)).sum())-v0
                    vs2 = self._plate_cont_sed(pl)
                    self.sed_ledger['return_state'] = self.sed_ledger.get('return_state', 0.)+vs2-vs1
                    vs1 = vs2
            nc = getattr(self, 'new_continent', None)
            if cons:                                    # 'conservative': the plate nodes under the arcs (forward map)
                conv = nc[wJ] if nc is not None else np.zeros(J.size, bool)
                cj = J
            else:
                conv = nc[ws] if nc is not None else np.zeros(ws.size, bool)
                cj = js
            if conv.any():                              # each plate node once: two world nodes can read the same one
                uc = np.unique(cj[conv])                   # (booked twice until the thirty-ninth pass; ledger only)
                pl.cont[uc] = True
                if darc is not None:
                    # Multiple world cells can convert the same plate cell.
                    # Average their surviving surface layers by source area.
                    ids, inv = np.unique(cj[conv], return_inverse=True)
                    src = ws[conv]
                    load = np.bincount(inv, weights=w['arc_load'][src]*a[src])/np.bincount(inv, weights=a[src])
                    pl.arc_load[ids] = np.minimum(load, np.maximum(pl.thick[ids]-p['ocean_thick_m'], 0.))
                pl.orog[uc] = self.t
                self.ledger['arc_continent'] = self.ledger.get('arc_continent', 0.)+float((pl.thick[uc]*a[uc]).sum())
                self.sed_ledger['arc_continent'] += self._plate_cont_sed(pl)-vs1
            hit = np.zeros(g.size, bool)
            if cons:                                    # 'conservative': marks and thermal ages by the forward map
                hit[J[marked[wJ]]] = True
                pl.orog[hit] = self.t
                sel = tchg[wJ]
                pl.therm[J[sel]] = w['therm'][wJ[sel]]
            else:
                hit[js[marked[ws]]] = True
                pl.orog[hit] = self.t
                sel = tchg[ws]                           # C: thermal ages changed at world nodes this plate feeds
                pl.therm[js[sel]] = w['therm'][ws[sel]]
            if p['collision_lithosphere'] == 'material' and p['lithosphere'] == 'thermal_age':
                targets, cells = (J, wJ) if cons else (js, ws)
                cleared = targets[sel & (w['therm'][cells] == self.t)]
                _collision_roots(pl, d_vol, cleared, self.t, p)
            pl.cont[new] = w['cont'][wn[new]]
            pl.thick[new] = w['thick'][wn[new]]
            pl.born[new] = w['born'][wn[new]]
            pl.orog[new] = w['orog'][wn[new]]
            pl.therm[new] = w['therm'][wn[new]]
            pl.sed[new] = w['sed'][wn[new]]
            pl.rock[new] = w['rock'][wn[new]]
            pl.cold[new] = w['cold'][wn[new]]
            if darc is not None:
                pl.arc_load[new] = w['arc_load'][wn[new]]
            pl.under[new] = 0
            pl.slab[new] = 0
            self.ledger['new_nodes'] += float((pl.thick[new]*a[new]*pl.cont[new]).sum())
            self.sed_ledger['new_nodes'] += float((pl.sed[new]*a[new]*pl.cont[new]).sum())
            # consumed nodes can still be read by a world node of this plate (the forward and backward maps are not
            # exact inverses) and get this step's increments, or become continental (arcs), after pass 1 booked them:
            # book what leaves with them at its value now (thirty-eighth pass; ledgers only, the fields are unchanged)
            cc1, th1, sd1 = booked[k]
            now_c = gone & pl.cont
            d_th = (np.where(now_c, pl.thick, 0.).astype(np.float64)-th1)*a
            d_sd = (np.where(now_c, pl.sed, 0.).astype(np.float64)-sd1)*a
            self.ledger['collision_out'] -= float(d_th[cc1].sum())
            self.ledger['cont_subducted'] -= float(d_th[~cc1].sum())
            self.sed_ledger['collision_out'] -= float(d_sd[cc1].sum())
            self.sed_ledger['cont_subducted'] -= float(d_sd[~cc1].sum())
            pl.mask[gone] = False
            pl.mask[new] = True
            pl.cont[~pl.mask] = False
            pl.slab[~pl.mask] = 0
            hole, src = plate_holes(pl.mask, g.nbr)
            if rule in ('virtual', 'advected', 'footprint') and hole.any():
                # Only continental holes need stored columns. Ocean reads
                # are resolved on demand in _claims, after the next rotation.
                hn = np.flatnonzero(hole)
                hole[hn] = pl.cont[src[hn]]
            if hole.any():
                hs = src[hole]
                pl.mask[hole] = True
                # Prescribed host transfers can enclose an empty cell even
                # under nearest claims. Copying a full continental column
                # into it would manufacture crust and sediment.
                share = rule == 'coverage' or getattr(self, 'conserve_refills', False)
                if share:
                    hn = np.flatnonzero(hole); us = np.unique(src[hn])
                    v0 = float((pl.thick[us].astype(np.float64)*a[us]*pl.cont[us]).sum())
                    s0 = float((pl.sed[us].astype(np.float64)*a[us]*pl.cont[us]).sum())
                for arr in (pl.cont, pl.thick, pl.born, pl.orog, pl.sed, pl.slab, pl.therm, pl.rock, pl.cold, pl.arc_load):
                    arr[hole] = arr[hs]
                if share:
                    spread_columns(pl, hn, src[hn], a)
                    both = np.concatenate([us, hn])
                    self.ledger['holes'] += float((pl.thick[both].astype(np.float64)*a[both]*pl.cont[both]).sum())-v0
                    self.sed_ledger['holes'] += float((pl.sed[both].astype(np.float64)*a[both]*pl.cont[both]).sum())-s0
                else:
                    self.ledger['holes'] += float((pl.thick[hole]*a[hole]*pl.cont[hole]).sum())
                    self.sed_ledger['holes'] += float((pl.sed[hole]*a[hole]*pl.cont[hole]).sum())
                self.area_ledger['holes'] = self.area_ledger.get('holes', 0.)+float(a[hole & pl.cont].sum())
            self.holes_filled = getattr(self, 'holes_filled', 0)+int(hole.sum())
            if dcold is not None:                           # unwarmed thickening: continental, within the thickness
                pl.cold[:] = np.where(pl.mask & pl.cont, np.clip(pl.cold, 0., pl.thick), 0.)
            if darc is not None:
                pl.arc_load[~pl.cont] = 0.
                np.minimum(pl.arc_load, pl.thick, out=pl.arc_load, where=pl.cont)
        # collision volume that reached a world node no plate node reads is lost. Its removal is already booked in
        # pass 1 (collision_out) and what arrives is booked as increments, so it is counted here, not booked again
        # (until the thirty-eighth pass it was also booked as ledger 'cont_lost_other': a double count)
        self.erosion_totals['collision_volume_unread_m3'] = self.erosion_totals.get('collision_volume_unread_m3', 0.)+float(
            dVc[self.new_crust].sum())
        self._wn = {pl.id: wn for pl, wn in zip(self.plates, wns)}   # raster -> world maps (B-b reuses them)
