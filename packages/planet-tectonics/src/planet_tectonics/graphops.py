"""Graph kernels on the cube-sphere node graph: nearest labelled node, connected components, holes in a plate mask."""
import heapq
import numpy as np

from planet_grid.jit import njit



@njit(cache=True)
def nearest_label(source_label, nbr, dist):
    """Label of the nearest labelled node (label >= 0) for every node (multi-source Dijkstra)."""
    n = source_label.shape[0]
    d = np.full(n, 1e30)
    lab = source_label.copy()
    heap = [(0.0, -1)]
    heap.pop()
    for i in range(n):
        if source_label[i] >= 0:
            d[i] = 0.
            heapq.heappush(heap, (0., i))
    _spread_labels(lab, d, heap, nbr, dist)
    return lab, d


@njit(cache=True)
def fill_label_gaps(source_label, nbr, dist):
    """Nearest labels on a reciprocal graph with positive edge lengths, starting at the borders of its gaps."""
    n, degree = nbr.shape
    d = np.full(n, 1e30)
    lab = source_label.copy()
    heap = [(0.0, -1)]
    heap.pop()
    for i in range(n):
        if source_label[i] >= 0:
            d[i] = 0.
            continue
        source = n
        for k in range(degree):
            j = nbr[i, k]
            if j < 0 or source_label[j] < 0:
                continue
            # Read the source's outgoing length. The reference pops equal-distance sources in node order.
            for kk in range(degree):
                if nbr[j, kk] == i:
                    v = dist[j, kk]
                    if v < d[i] or (v == d[i] and source != n and j < source):
                        d[i] = v
                        source = j
                    break
        if source < n:
            lab[i] = source_label[source]
            heapq.heappush(heap, (d[i], i))
    _spread_labels(lab, d, heap, nbr, dist)
    return lab, d


@njit(cache=True)
def _spread_labels(lab, d, heap, nbr, dist):
    while len(heap) > 0:
        h, i = heapq.heappop(heap)
        if h > d[i]:
            continue
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0:
                continue
            v = h+dist[i, k]
            if v < d[j]:
                d[j] = v; lab[j] = lab[i]
                heapq.heappush(heap, (v, j))



@njit(cache=True)
def components(mask, nbr):
    """Connected-component label of every mask node (-1 elsewhere)."""
    n = mask.shape[0]
    lab = np.full(n, -1, np.int64)
    work = np.empty(n, np.int64)
    c = 0
    for s in range(n):
        if not mask[s] or lab[s] >= 0:
            continue
        lab[s] = c; work[0] = s; w = 1
        while w > 0:
            w -= 1; i = work[w]
            for k in range(nbr.shape[1]):
                j = nbr[i, k]
                if j >= 0 and mask[j] and lab[j] < 0:
                    lab[j] = c; work[w] = j; w += 1
        c += 1
    return lab



@njit(cache=True)
def plate_holes(mask, nbr):
    """Unset raster nodes whose every neighbour is set, and the neighbour to copy from (sampling holes left by the
    nearest-node forward/backward maps not being exact inverses; real plate edges always touch unset nodes)."""
    n = mask.shape[0]
    hole = np.zeros(n, np.bool_)
    src = np.full(n, -1, np.int64)
    for i in range(n):
        if mask[i]:
            continue
        ok = True; first = -1
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0:
                continue
            if not mask[j]:
                ok = False; break
            if first < 0:
                first = j
        if ok and first >= 0:
            hole[i] = True; src[i] = first
    return hole, src



@njit(cache=True)
def shortest_paths(src, nbr, dist):
    """Single-source Dijkstra from node src: the cost to every node and its predecessor on a cheapest path (-1: none).
    Edges with dist >= 1e29 are closed."""
    n = nbr.shape[0]
    d = np.full(n, 1e30)
    pred = np.full(n, -1, np.int64)
    d[src] = 0.
    heap = [(0.0, src)]
    while len(heap) > 0:
        h, i = heapq.heappop(heap)
        if h > d[i]:
            continue
        for k in range(nbr.shape[1]):
            j = nbr[i, k]
            if j < 0 or dist[i, k] >= 1e29:
                continue
            v = h+dist[i, k]
            if v < d[j]:
                d[j] = v; pred[j] = i
                heapq.heappush(heap, (v, j))
    return d, pred



@njit(cache=True)
def _root(par, i):
    while par[i] != i:
        par[i] = par[par[i]]
        i = par[i]
    return i


@njit(cache=True)
def two_big_pieces(blocked, nbr, area, floor):
    """Whether the unblocked nodes may hold two connected pieces of area >= floor: an exact screen for _chord_line,
    counting the pieces that touch a blocked node (the caller makes sure no other piece can reach floor). The unblocked nodes beside the blocked ones are
    grouped into strips (connected among themselves, so each lies in one piece); one breadth-first fill grows from all
    strips at once, and strips whose fills meet are merged (union-find). A merged class whose frontier is empty holds
    its whole piece. Returns False as soon as at most one class can still be a big piece (the others exhausted below
    floor): then the exact labelling has at most one piece >= floor and rejects the cut. Returns True when two
    exhausted classes reach floor, or when half the nodes are reached with two classes at floor (the caller then
    labels the pieces exactly). Exhausted pieces count as small only below floor (1 - 1e-9), so summation order never
    turns a piece the exact count calls big into a small one."""
    n = blocked.shape[0]
    m = nbr.shape[1]
    small = floor*(1.-1e-9)
    seed = np.zeros(n, np.bool_)
    seeds = np.empty(n, np.int64); ns = 0
    for i in range(n):
        if blocked[i]:
            for k in range(m):
                j = nbr[i, k]
                if j >= 0 and not blocked[j] and not seed[j]:
                    seed[j] = True; seeds[ns] = j; ns += 1
    cls = np.full(n, -1, np.int64)
    queue = np.empty(n, np.int64)
    stack = np.empty(n, np.int64)
    tail = 0
    nc = 0
    for q in range(ns):                                  # the strips: one class each
        s0 = seeds[q]
        if cls[s0] >= 0:
            continue
        cls[s0] = nc; stack[0] = s0; sp = 1
        while sp > 0:
            sp -= 1; i = stack[sp]
            queue[tail] = i; tail += 1
            for k in range(m):
                j = nbr[i, k]
                if j >= 0 and seed[j] and cls[j] < 0:
                    cls[j] = nc; stack[sp] = j; sp += 1
        nc += 1
    par = np.arange(nc)
    acc = np.zeros(nc)
    live = np.zeros(nc, np.int64)
    for t in range(tail):
        live[cls[queue[t]]] += 1
    head = 0
    while head < tail:
        i = queue[head]; head += 1
        ri = _root(par, cls[i])
        acc[ri] += area[i]
        live[ri] -= 1
        for k in range(m):
            j = nbr[i, k]
            if j < 0 or blocked[j]:
                continue
            if cls[j] < 0:
                cls[j] = ri; queue[tail] = j; tail += 1
                live[ri] += 1
            else:
                rj = _root(par, cls[j])
                if rj != ri:                             # the same piece: merge the classes
                    par[rj] = ri
                    acc[ri] += acc[rj]; live[ri] += live[rj]
        if (head & 63) == 0 or head == tail:
            nlive = 0; nbig_done = 0; nbig = 0
            for c in range(nc):
                if par[c] != c:
                    continue
                if live[c] > 0:
                    nlive += 1
                    if acc[c] >= small:
                        nbig += 1
                elif acc[c] >= small:
                    nbig_done += 1; nbig += 1
            if nlive+nbig_done <= 1:
                return False
            if nbig_done >= 2:
                return True
            if nbig >= 2 and 2*head >= n:
                return True
    nbig = 0
    for c in range(nc):
        if par[c] == c and acc[c] >= small:
            nbig += 1
    return nbig >= 2



@njit(cache=True)
def trace_cut(cut, pred, s, e, nbr, axis):
    """Mark on cut the cheapest path e -> s (pred from shortest_paths), filling each diagonal step with a node both
    ends reach along an axis, so the marked nodes close against an 8-neighbour fill."""
    i = e
    cut[s] = True
    while i != s and i >= 0:
        cut[i] = True
        j = pred[i]
        if j < 0:
            break
        for k in range(nbr.shape[1]):
            if nbr[i, k] == j and not axis[i, k]:
                done = False
                for a in range(nbr.shape[1]):
                    if done or not axis[i, a] or nbr[i, a] < 0:
                        continue
                    m = nbr[i, a]
                    for b in range(nbr.shape[1]):
                        if axis[j, b] and nbr[j, b] == m:
                            cut[m] = True; done = True
                            break
        i = j


def spread_columns(pl, dst, src, area, names=('thick', 'sed', 'rock', 'cold', 'arc_load')):
    """claim_rule 'coverage' (pass 143, journal 200): refilled nodes `dst` that copied a continental node `src` take
    their crust from it. Each continental source's column (thickness, sediment, lithified sediment: volumes per area)
    is spread evenly over the source and every node filled from it, so the plate's volumes are unchanged. Under
    'coverage' a plate owns the cells it covers more than half of, node or no node, and the conservative read already
    spreads a neighbour's column over such a cell; a refill that copied the whole column made crust (journal 200)."""
    c = pl.cont[src]
    d, s = dst[c], src[c]
    if not d.size:
        return
    us = np.unique(s)
    f = np.ones(area.shape[0])
    f[us] = area[us]/(area[us]+np.bincount(s, weights=area[d], minlength=area.shape[0])[us])
    for name in names:
        arr = getattr(pl, name)
        arr[us] = (arr[us]*f[us]).astype(arr.dtype)
        arr[d] = arr[s]
