"""Group adjacent delivery points along the same active contact. Diagnostic only."""
import numpy as np
from planet_tectonics.crust_kernels import collision_kernel


def pools(nodes, owner, continental, nbr):
    """Label connected source cells, keeping ocean and continental recipients distinct."""
    todo = set(nodes.tolist())
    label = np.full(len(owner), -1, np.int64)
    groups = []
    for start in nodes:
        if start not in todo:
            continue
        todo.remove(start)
        group = [int(start)]
        for i in group:
            for j in nbr[i]:
                if j in todo and owner[j] == owner[i] and continental[j] == continental[i]:
                    todo.remove(j)
                    group.append(int(j))
        label[group] = len(groups)
        groups.append(group)
    return label, groups


def pool_volume(g, owner, cont, src, original, labels, distance):
    index, groups = pools(np.flatnonzero(src), owner, cont, g.nbr)
    ids = np.flatnonzero(original)
    pool = index[labels[ids]]
    assert (pool >= 0).all()
    weight = g.area[ids]*collision_kernel(distance[ids])
    mass = np.bincount(index[src > 0], weights=src[src > 0])
    capacity = np.bincount(pool, weights=weight)
    assert (capacity > 0).all()
    sizes = np.array([len(group) for group in groups])
    changed = sizes[pool] > 1
    shared = original.copy()
    shared[ids[changed]] = (mass[pool[changed]]*weight[changed])/capacity[pool[changed]]
    np.testing.assert_allclose(np.bincount(pool, weights=shared[ids]), mass, rtol=1e-10)
    np.testing.assert_allclose(shared.sum(), src.sum(), rtol=1e-10)
    # Great-circle diameter is a lower bound for along-contact travel.
    spans = np.zeros(len(groups))
    for i in np.flatnonzero(sizes > 1):
        xyz = g.xyz[groups[i]]
        spans[i] = g.radius/1000*np.arccos(np.clip((xyz@xyz.T).min(), -1, 1))
    return shared, dict(max_span_km=float(max(spans)), max_pool=int(max(sizes)),
                        over_300_km3=float(mass[spans > 300].sum()/1e9),
                        redistributed_km3=float(abs(shared-original).sum()/2e9))


def extremes(s, out):
    """Follow the solver's actual world-to-material collision return."""
    x = np.flatnonzero((out > 0) & ~s.new_crust)
    slot = s.owner_slot[x]
    j = s._claim_idx[slot, x]
    sites, inv = np.unique(slot.astype(np.int64)*s.g.size+j, return_inverse=True)
    v = np.bincount(inv, weights=out[x])
    depth = v/s.g.area[sites % s.g.size]
    return dict(shared_extreme_km3=float(v[depth >= 10000].sum()/1e9),
                shared_depth_m=float(depth.max(initial=0)), shared_unread_km3=float(out[s.new_crust].sum()/1e9))


def local_volume(g, owner, cont, src, original, labels, distance, *, unread=None):
    """Exchange volume only between adjacent source catchments, weighted by their capacity."""
    balanced = unread is not None
    ids = np.flatnonzero(original if not balanced else np.where(unread, 0., original))
    if not len(ids):
        return original.copy(), dict(max_span_km=0., max_pool=0, over_300_km3=0., redistributed_km3=0.)
    source = labels[ids]
    if balanced:
        src = np.bincount(source, weights=original[ids], minlength=g.size)
    nodes = np.flatnonzero(src)
    weight = g.area[ids]*collision_kernel(distance[ids])
    cap = np.bincount(source, weights=weight, minlength=g.size)
    neighbours = np.column_stack((nodes, g.nbr[nodes]))
    own = nodes[:, None]
    use = ((neighbours >= 0) & (src[neighbours] > 0) & (owner[own] == owner[neighbours])
           & (cont[own] == cont[neighbours]))
    # At a face corner a topology may repeat an edge. Count each catchment once.
    i, j = np.nonzero(use)
    edges = np.unique(nodes[i]*g.size+neighbours[i, j])
    left, right = np.divmod(edges, g.size)
    capacity = np.bincount(left, weights=cap[right], minlength=g.size)
    if balanced:
        # Exchange the same fraction of capacity in both directions. The
        # diagonal retains unused volume so no column needs a negative debit.
        frac = cap[right]/np.maximum(capacity[left], capacity[right])
        diag = left == right
        frac[diag] = 1-np.bincount(left[~diag], weights=frac[~diag], minlength=g.size)[left[diag]]
        assert (frac >= 0).all()
        amounts = src[left]*frac
    else:
        amounts = src[left]*(cap[right]/capacity[left])
    np.testing.assert_allclose(np.bincount(left, weights=amounts, minlength=g.size), src, rtol=1e-10)
    allocated = np.bincount(right, weights=amounts, minlength=g.size)
    changed = np.bincount(left, minlength=g.size) > 1
    out = original.copy()
    h = changed[source]
    out[ids[h]] = weight[h]*(allocated[source[h]]/cap[source[h]])
    np.testing.assert_allclose(np.bincount(source, weights=out[ids], minlength=g.size), allocated, rtol=1e-10)
    if balanced:
        np.testing.assert_array_equal(out[unread], original[unread])
        np.testing.assert_allclose(out.sum(), original.sum(), rtol=1e-10)
    dots = (g.xyz[left]*g.xyz[right]).sum(1)
    span = g.radius/1e3*np.arccos(np.clip(dots, -1, 1))
    return out, dict(max_span_km=float(span.max()), max_pool=int(np.bincount(left).max()),
                     over_300_km3=float(amounts[span > 300].sum()/1e9),
                     redistributed_km3=float(abs(out-original).sum()/2e9))
