"""Crust kernels: start-crust quantile mapping, margin shortening, edge collapse, pure-shear rifting, arc-band spreading
and trench fluxes from consumed area."""
import heapq
import numpy as np

from planet_grid.jit import njit

from planet_tectonics.graphops import nearest_label
from planet_tectonics.params import EARTH_STABLE_CRUST_KM, EARTH_STABLE_CRUST_Q



def quantile_map(values, weights, q=EARTH_STABLE_CRUST_Q, target=EARTH_STABLE_CRUST_KM):
    """Map values onto a target distribution by their area-weighted rank (mid-rank of each node's area), keeping their
    order; ranks beyond the outermost quantiles take the end values."""
    o = np.argsort(values, kind='stable')
    c = np.cumsum(weights[o]); u = (c-.5*weights[o])/c[-1]
    out = np.empty(len(values))
    out[o] = np.interp(u, q, target)
    return out



def margin_shortening(near, d, dom, s, thick, area, dt, d_belt, sg_belt, d_fore, sg_fore, cap=.3, match=False):
    """Volume-conserving upper-plate shortening (m of crust per node over dt). For every trench segment (the nodes
    whose nearest overriding trench node is the same, `near`), crust is taken from the foreland band (Gaussian in
    trench distance d at d_fore +- sg_fore) at s * thick per unit trench length, at most `cap` of a column, and the
    same volume is added to the belt (Gaussian at d_belt +- sg_belt) of that segment. dom: continental nodes of the
    overriding plate within reach. Segments without belt nodes move nothing.
    match (shortening_match, journal 87): the belt is not renormalised to the nodes it has. Each belt node receives the
    trench flux at its own Gaussian weight, s * T_f * dt * g_belt (T_f the segment's gf-weighted foreland thickness),
    as the foreland gives s * T * dt * g_fore; the segment moves the smaller of the two volumes (both sides scaled to
    it). A segment whose belt is missing (an oceanic forearc, or a few continental nodes in the Gaussian's tail) then
    moves little, instead of putting its whole foreland's volume on those nodes (+20-120 km in one Myr)."""
    gf = np.exp(-.5*((d-d_fore)/sg_fore)**2)/(sg_fore*np.sqrt(2*np.pi))
    gb = np.exp(-.5*((d-d_belt)/sg_belt)**2)/(sg_belt*np.sqrt(2*np.pi))
    seg = np.where(dom, near, -1)
    m = seg >= 0
    nseg = int(near.max())+1 if m.any() else 0
    out = np.zeros(d.shape[0])
    if nseg == 0:
        return out
    sg = np.maximum(seg, 0)
    bw = np.where(m, gb*area, 0.)
    B = np.bincount(seg[m], weights=bw[m], minlength=nseg)
    sink = np.where(m, -np.minimum(s*dt*thick*gf, cap*thick), 0.)
    if not match:
        sink = np.where(m & (B[sg] > 0), sink, 0.)
        Rv = np.bincount(seg[m], weights=(sink*area)[m], minlength=nseg)            # m^3 removed per segment (<= 0)
        add = np.where(m, -Rv[sg]*bw/np.maximum(B[sg], 1e-300)/area, 0.)
        return sink+add
    fw = np.where(m, gf*area, 0.)
    Tf = np.bincount(seg[m], weights=(thick*fw)[m], minlength=nseg)/np.maximum(
        np.bincount(seg[m], weights=fw[m], minlength=nseg), 1e-300)
    a = np.where(m, s*dt*Tf[sg]*gb, 0.)                                          # belt at the trench flux (m)
    R = -np.bincount(seg[m], weights=(sink*area)[m], minlength=nseg)             # m^3 the foreland gives (>= 0)
    Acap = np.bincount(seg[m], weights=(a*area)[m], minlength=nseg)              # m^3 the belt takes at that flux
    M = np.minimum(R, Acap)
    fs = np.where(R > 0, M/np.maximum(R, 1e-300), 0.)
    fa = np.where(Acap > 0, M/np.maximum(Acap, 1e-300), 0.)
    return np.where(m, sink*fs[sg]+a*fa[sg], 0.)



@njit(cache=True)
def edge_spread(th, cont, kap, excess, owner, ocean_ok, h, nbr, dist, axis, area):
    """Collapse flux of thick continental crust across the coastline (one explicit substep of length h, years): from a
    continental node i with excess thickness E_i over the collapse threshold into each axis neighbour j that is
    oceanic, owned by the same plate and not on a plate boundary: kap_i * E_i / d * (sqrt(a_i a_j) / d) * h m^3.
    Conservative; never takes more than the excess."""
    n = th.shape[0]
    out = th.copy()
    for i in range(n):
        if not cont[i] or excess[i] <= 0. or kap[i] <= 0.:
            continue
        tot = 0.
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0 or not axis[i, k] or cont[j] or not ocean_ok[j] or owner[j] != owner[i]:
                continue
            d = dist[i, k]
            tot += kap[i]*excess[i]/d*(np.sqrt(area[i]*area[j])/d)*h
        if tot <= 0.:
            continue
        scale = min(1., excess[i]*area[i]/tot)
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0 or not axis[i, k] or cont[j] or not ocean_ok[j] or owner[j] != owner[i]:
                continue
            d = dist[i, k]
            f = kap[i]*excess[i]/d*(np.sqrt(area[i]*area[j])/d)*h*scale
            out[i] -= f/area[i]
            out[j] += f/area[j]
    return out



@njit(cache=True)
def _zone_dijkstra(g, zone, nbr, dist, cutoff, dd, touched):
    """Distances from node g to the zone nodes within cutoff, through zone nodes only. Fills dd (inf elsewhere) and
    returns the number of touched nodes listed in `touched` (g first); the caller resets dd[touched[:m]] = inf."""
    heap = [(0.0, g)]
    dd[g] = 0.
    touched[0] = g; m = 1
    while len(heap) > 0:
        h, i = heapq.heappop(heap)
        if h > dd[i]:
            continue
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0 or not zone[j]:
                continue
            v = h+dist[i, k]
            if v < dd[j] and v <= cutoff:
                if dd[j] == np.inf:
                    touched[m] = j; m += 1
                dd[j] = v
                heapq.heappush(heap, (v, j))
    return m



def rift_pure_shear(rows, area, thick, zone, nbr, dist, W, Tb, opened=None):
    """Pure-shear stretching of the zone around rift gap nodes (rift_rule 'pure_shear', see PARAMS). opened: the new
    area each gap node opens (m^2, per node; default its own cell area). rift_area 'plates' (pass 110) passes the area
    the plate rasters switch on over each gap, so the zone gives exactly the volume the new plate nodes receive; a gap
    that opens no area (opened 0) takes no volume and reads Tg 0. See _rift_pure_shear_kernel."""
    if opened is None:
        opened = area
    return _rift_pure_shear_kernel(rows, area, np.ascontiguousarray(opened, dtype=np.float64), thick, zone, nbr, dist,
                                   W, Tb)


@njit(cache=True)
def _rift_pure_shear_kernel(rows, area, opened, thick, zone, nbr, dist, W, Tb):
    """Pure-shear stretching of the zone around rift gap nodes (rift_rule 'pure_shear', see PARAMS).
    rows: gap nodes; zone: continental nodes that may stretch (not gaps); W: half-width (m) of the linear strain taper,
    measured from the gap cell's edge (half its spacing). Returns per row the strain-weighted mean zone thickness Tbar
    (before stretching), the gap crust Tg (0 where it would be thinner than Tb: breakup, or no zone), and per node the
    thinning dT (<= 0).
    Zone node i takes c_i = sum over rifting gaps g of a_g k_ig / K_g (K_g = sum_j a_j k_jg) and thins to
    T_i exp(-c_i); gap g receives its share a_g k_ig / (K_g c_i) of every removed volume, so the volume is conserved
    exactly; Tg = Tbar for small strain, less for a gap that is wide against W (a 46 km cell opening into a 100 km
    zone is a finite stretch). a_g above is opened[g], the area the gap opens (its cell's area unless rift_area
    'plates'); the gap cell's radius stays its own cell's."""
    n = area.shape[0]
    R = rows.shape[0]
    dd = np.full(n, np.inf)
    touched = np.empty(n, np.int64)
    K = np.zeros(R); S = np.zeros(R)
    for r in range(R):
        g = rows[r]
        rg = .5*np.sqrt(area[g])
        m = _zone_dijkstra(g, zone, nbr, dist, W+rg, dd, touched)
        for q in range(1, m):
            j = touched[q]
            k = 1.-max(dd[j]-rg, 0.)/W
            if k > 0.:
                K[r] += area[j]*k; S[r] += area[j]*k*thick[j]
        for q in range(m):
            dd[touched[q]] = np.inf
    Tbar = np.where(K > 0., S/np.maximum(K, 1e-300), 0.)
    ok = (K > 0.) & (Tbar >= Tb)
    for r in range(R):
        if opened[rows[r]] <= 0.:
            ok[r] = False
    # finite strain makes Tg < Tbar (the gap is part of the stretched zone); gaps whose Tg falls below Tb break up,
    # and the rest is recomputed without them (a few rounds at most)
    for it in range(20):
        c, dT, Tg = _pure_shear_apply(rows, ok, K, area, opened, thick, zone, nbr, dist, W, dd, touched)
        bad = ok & (Tg < Tb)
        if not bad.any():
            break
        ok &= ~bad
    return Tbar, Tg, dT



@njit(cache=True)
def _pure_shear_apply(rows, ok, K, area, opened, thick, zone, nbr, dist, W, dd, touched):
    n = area.shape[0]
    R = rows.shape[0]
    c = np.zeros(n)
    for r in range(R):
        if not ok[r]:
            continue
        g = rows[r]
        rg = .5*np.sqrt(area[g])
        m = _zone_dijkstra(g, zone, nbr, dist, W+rg, dd, touched)
        for q in range(1, m):
            j = touched[q]
            k = 1.-max(dd[j]-rg, 0.)/W
            if k > 0.:
                c[j] += opened[g]*k/K[r]
        for q in range(m):
            dd[touched[q]] = np.inf
    dT = np.zeros(n)
    for i in range(n):
        if c[i] > 0.:
            dT[i] = -thick[i]*(1.-np.exp(-c[i]))
    Tg = np.zeros(R)
    for r in range(R):
        if not ok[r]:
            continue
        g = rows[r]
        rg = .5*np.sqrt(area[g])
        m = _zone_dijkstra(g, zone, nbr, dist, W+rg, dd, touched)
        v = 0.
        for q in range(1, m):
            j = touched[q]
            k = 1.-max(dd[j]-rg, 0.)/W
            if k > 0.:
                v += -dT[j]*area[j]*(opened[g]*k/K[r])/c[j]
        for q in range(m):
            dd[touched[q]] = np.inf
        Tg[r] = v/opened[g]
    return c, dT, Tg



def spread_to_band(vol, near, d, band, d0, sg, area):
    """Thickness (m) that spreads the volumes vol (m^3 at nodes) over the arc band of each one's nearest trench node:
    Gaussian in trench distance d at d0 +- sg over the band nodes with the same nearest trench node, normalized so the
    volume is conserved. A volume whose trench node has no band node stays where it is (B-d, thirty-ninth pass)."""
    n = vol.size
    out = np.zeros(n)
    src = np.flatnonzero(vol > 0)
    if src.size == 0:
        return out
    key = np.where(near >= 0, near, -1)
    V = np.zeros(n); np.add.at(V, key[src][key[src] >= 0], vol[src][key[src] >= 0])
    wgt = np.where(band & (key >= 0), np.exp(-.5*((d-d0)/sg)**2), 0.)
    S = np.zeros(n); np.add.at(S, np.where(wgt > 0, key, 0), wgt*area*(wgt > 0))
    has = (wgt > 0) & (S[np.clip(key, 0, None)] > 0)
    out[has] = V[key[has]]*wgt[has]/S[key[has]]
    lone = (key[src] < 0) | (S[np.clip(key[src], 0, None)] <= 0)          # no band: stays on its node
    out[src[lone]] += vol[src[lone]]/area[src[lone]]
    return out



def spread_to_band_owner(vol, near, d, band, d0, sg, area, min_len, own, nbr, dist):
    """dock_spread 'owner' (pass 138, journal 195): as spread_to_band, but each volume goes to the band of the nearest
    overriding trench node of the same plate that owns a band, as trench_flux_consumed routes the arc flux: a trench
    node owns one where the Gaussian (d0 +- sg, a density in d) integrated over its band nodes (band, by nearest trench
    node) reaches min_len (m). On a staircase boundary the outer row's band holds only nodes far from d0, and
    spread_to_band normalized over them put the whole volume on one node (a 168 km spike in one step, seed 1006).
    The volume is spread over the owner's band with the Gaussian, normalized over that band (conserved). A volume
    with no owner on its plate stays on its node, as before."""
    n = vol.size
    out = np.zeros(n)
    src = np.flatnonzero(vol > 0)
    if src.size == 0:
        return out
    key = np.where(band & (near >= 0), near, -1)
    shape = np.exp(-.5*((d-d0)/sg)**2)/(sg*np.sqrt(2*np.pi))
    member = key >= 0
    integ = np.bincount(key[member], weights=(shape*area)[member], minlength=n)
    owns = integ >= min_len
    near2, _ = nearest_label(np.where(owns, np.arange(n), -1).astype(np.int64), nbr, dist)
    k = near[src]
    to = np.where(k >= 0, near2[np.clip(k, 0, None)], -1)
    sel = to >= 0
    to[sel] = np.where(own[to[sel]] == own[k[sel]], to[sel], -1)
    got = to >= 0
    V = np.bincount(to[got], weights=vol[src][got], minlength=n)
    m = member & (V[np.clip(key, 0, None)] > 0)
    out[m] = V[key[m]]*shape[m]/integ[key[m]]
    lone = src[~got]
    out[lone] += vol[lone]/area[lone]
    return out


@njit(cache=True)
def _find(parent, x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


@njit(cache=True)
def _area_groups(V, A, S, trench, own, nbr, starts):
    """Grouping walk of spread_to_band_area: union-find over trench nodes; V, A, S are summed onto each root."""
    n = V.size
    parent = np.arange(n)
    exhausted = np.zeros(n, np.bool_)
    seen = np.full(n, -1, np.int64)
    queue = np.empty(n, np.int64)
    for w in range(starts.size):
        k0 = starts[w]
        r = _find(parent, k0)
        if S[r] >= A[r] or exhausted[r]:
            continue
        for phase in range(2):                                    # its plate's piece first, then across plates
            if S[r] >= A[r]:
                break
            stamp = 2*w+phase
            p = own[k0]
            queue[0] = k0; seen[k0] = stamp
            head = 0; tail = 1
            while head < tail and S[r] < A[r]:
                x = queue[head]; head += 1
                for j in range(nbr.shape[1]):
                    y = nbr[x, j]
                    if y < 0 or seen[y] == stamp or (phase == 0 and own[y] != p):
                        continue
                    seen[y] = stamp; queue[tail] = y; tail += 1
                    if trench[y]:
                        ry = _find(parent, y)
                        if ry != r:                               # take in its group: band, volume and area
                            parent[ry] = r
                            V[r] += V[ry]; A[r] += A[ry]; S[r] += S[ry]
                            V[ry] = 0.; A[ry] = 0.; S[ry] = 0.
                            if S[r] >= A[r]:
                                break
        if S[r] < A[r]:                                           # the world ran out: the walk is not repeated
            exhausted[r] = True
    for t in range(n):
        if trench[t]:
            parent[t] = _find(parent, t)
    return parent


def spread_to_band_area(vol, varea, near, d, band, d0, sg, area, own, nbr):
    """dock_spread 'area' (pass 139, journal 196): docked arc crust spread over a band no smaller than its own area.
    vol (m^3) and varea (m^2) are the docked volume and the consumed area it came from, at nodes. Each goes to its
    nearest trench node (near), as spread_to_band. A trench node's band (band nodes with that nearest trench node) has
    an effective area, the band area weighted by the arc Gaussian (d0 +- sg) at unit peak. A trench node whose
    effective area is below the area docked onto it takes in the other trench nodes of its plate (own) in breadth-first
    order over the plate's connected nodes (nbr), with their bands and their docked crust, until the group's effective
    area reaches its docked area; the walk crosses the plate, not only the trench, because a real trench comes in
    separate pieces (journal 196 section 3). If the plate's piece has no more (a speck of a plate, one node among
    others), the walk goes on from the same node across any plate's nodes. The group's volume is spread over its band, normalized
    (conserved). Where every band covers its docked area this is spread_to_band exactly. A group with no band leaves
    its volume on its node, as before."""
    n = vol.size
    out = np.zeros(n)
    src = np.flatnonzero(vol > 0)
    if src.size == 0:
        return out
    key = np.where(near >= 0, near, -1)
    ks = key[src]
    V = np.zeros(n); np.add.at(V, ks[ks >= 0], vol[src][ks >= 0])
    A = np.zeros(n); np.add.at(A, ks[ks >= 0], varea[src][ks >= 0])
    wgt = np.where(band & (key >= 0), np.exp(-.5*((d-d0)/sg)**2), 0.)
    S = np.zeros(n); np.add.at(S, np.where(wgt > 0, key, 0), wgt*area*(wgt > 0))
    trench = key == np.arange(n)                                  # a trench node is its own nearest trench node
    root = _area_groups(V, A, S, trench, np.asarray(own, np.int64), np.asarray(nbr, np.int64),
                        np.flatnonzero(V > 0).astype(np.int64))
    g = np.where(key >= 0, root[np.clip(key, 0, None)], -1)       # each node's group (by its trench node)
    has = (wgt > 0) & (g >= 0)
    has[has] &= S[g[has]] > 0
    out[has] = V[g[has]]*wgt[has]/S[g[has]]
    gs = g[src]
    lone = (gs < 0) | (S[np.clip(gs, 0, None)] <= 0)              # no band in its group: stays on its node
    out[src[lone]] += vol[src[lone]]/area[src[lone]]
    return out


def trench_flux_consumed(A, near, d, ok, terms, area, min_len, own, nbr, dist):
    """Trench fluxes from consumed area (trench_flux 'consumed', B-d2, fortieth pass). A: oceanic area (m^2) consumed
    at each world node last step; near / d: nearest overriding trench node and the distance to it; ok: nodes of that
    node's plate within reach. Each consumed area is routed to the nearest overriding trench node of its plate that owns
    a band (Gaussian integral at arc_d0 150 +- 50 km over its band >= min_len; on a staircase boundary the outer row owns
    almost none), only where ok (consumption with no overriding trench of the receiving plate in reach, e.g. overlap at a
    transform, feeds nothing). own / nbr / dist: plate of each node and the graph. terms: (mask, H, d0, sg); each
    adds A_s x H on its mask's nodes of the band of s, weighted by its Gaussian in d and normalized by the Gaussian's
    integral over the whole band of s (all of its ok nodes), floored at min_len (m; a truncated band keeps the share it
    has, as the 'band' law does). Returns the thickness change (m) and the routed and unrouted areas (m^2)."""
    n = area.size
    out = np.zeros(n)
    if A is None or not (A > 0).any():
        return out, 0., 0.
    key = np.where(ok, near, -1)
    ref = np.exp(-.5*((d-150e3)/50e3)**2)/(50e3*np.sqrt(2*np.pi))
    owns_band = np.bincount(key[ok], weights=(ref*area)[ok], minlength=n) >= min_len
    near2, _ = nearest_label(np.where(owns_band, np.arange(n), -1).astype(np.int64), nbr, dist)
    to = np.where(ok & (near2 >= 0), near2, -1)
    to[to >= 0] = np.where(own[to[to >= 0]] == own[to >= 0], to[to >= 0], -1)
    got = (A > 0) & (to >= 0)
    As = np.bincount(to[got], weights=A[got], minlength=n)
    routed, unrouted = float(A[got].sum()), float(A[(A > 0) & ~got].sum())
    kk = np.clip(key, 0, None)
    for mask, H, d0, sg in terms:
        if H == 0:
            continue
        shape = np.exp(-.5*((d-d0)/sg)**2)/(sg*np.sqrt(2*np.pi))
        norm = np.bincount(key[ok], weights=(shape*area)[ok], minlength=n)
        norm = np.maximum(norm, min_len)
        out = out+np.where(mask & ok, As[kk]*H*shape/norm[kk], 0.)
    return out, routed, unrouted



# collision_spread 'earth' (journal 86): Earth's crustal thickening rate per unit continental area by distance from a
# continental collision (Bird 2003 CCB steps), relative to 0-100 km; GSRM v2.1 (Kreemer et al. 2014) areal shortening
# x CRUST1.0 thickness on continental crust (total >= 20 km) more than 300 km from SUB steps, on n = 217
# (outputs/planet-calibration/precheck-p64-bundle/collision_kernel.py). Zero beyond the last edge.
COLLISION_KERNEL_KM = np.array([0., 100., 200., 300., 400., 500., 600., 800., 1000., 1250., 1500., 2000., 3000.])
COLLISION_KERNEL = np.array([1., .450, .303, .190, .133, .145, .114, .101, .072, .034, .031, .005])


def collision_kernel(d_m):
    """COLLISION_KERNEL at distances d (m); zero beyond COLLISION_KERNEL_KM[-1]."""
    i = np.searchsorted(COLLISION_KERNEL_KM, np.asarray(d_m)/1e3, side='right')-1
    return np.where((i >= 0) & (i < COLLISION_KERNEL.size), COLLISION_KERNEL[np.clip(i, 0, COLLISION_KERNEL.size-1)], 0.)


def eclogite_loss(th, cont, thick_m, tau_myr, dt_myr):
    """R (eclogite_rule 'foundering', see PARAMS): thickness change (m, <= 0) of continental crust thicker than
    thick_m over dt_myr; the excess decays with time constant tau_myr."""
    return -np.where(cont, np.clip(th-thick_m, 0, None), 0.)*(-np.expm1(-dt_myr/tau_myr))
