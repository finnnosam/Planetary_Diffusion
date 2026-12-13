"""Measure material deliveries. Optionally postpone consumption under isolated patches."""
from unittest.mock import patch
import numba
import numpy as np
from planet_tectonics import composition as comp


@numba.njit(cache=True)
def patch_size(cont, owner, nbr):
    size = np.zeros(len(cont), np.int64)
    queue = np.empty(len(cont), np.int64)
    for i in range(len(cont)):
        if not cont[i] or size[i]:
            continue
        queue[0] = i
        size[i] = -1
        n = 1
        j = 0
        while j < n:
            w = queue[j]
            for v in nbr[w]:
                if v >= 0 and owner[v] == owner[i] and cont[v] and size[v] == 0:
                    size[v] = -1
                    queue[n] = v
                    n += 1
            j += 1
        for j in range(n):
            size[queue[j]] = n
    return size


def postpone(s, sizes):
    """Keep buried continental material on its original plate until the patch grows or moves."""
    threshold = s.p['hidden_steps']
    assert threshold > 0 and s.p['claim_rule'] == 'nearest'
    amount = count = 0
    for k, p in enumerate(s.plates):
        j = np.flatnonzero(p.mask & p.cont & (p.under >= threshold))
        if not j.size:
            continue
        w = s._forward_nodes(p)[j]
        sel = (s.owner_slot[w] != k) & (sizes[w] > 0) & (sizes[w] <= 2)
        if not sel.any():
            continue
        j = j[sel]
        amount += s.g.area[j]@p.thick[j]
        count += len(j)
        p.under[j] = threshold-1
    return dict(held_km3=amount/1e9, held_cells=count)


def deposits(s, sizes, src, out, labels):
    """Separate recipient patch size from the number reached by the nearest-source partition."""
    g = s.g
    np.testing.assert_allclose(src.sum(), out.sum(), rtol=1e-10)
    hit = np.flatnonzero(out > 0)
    assert np.all(labels[hit] >= 0)
    donor = labels[hit]
    n = np.bincount(donor, minlength=g.size)
    np.testing.assert_allclose(np.bincount(donor, weights=out[hit], minlength=g.size), src, rtol=1e-10)
    size = sizes[donor]
    group = np.select([size == 0, size <= 2, n[donor] <= 2], [0, 1, 2], default=3)
    # Same material destinations as _update_rasters, before float32 storage.
    live = ~s.new_crust[hit]
    x = hit[live]
    slot = s.owner_slot[x]
    j = s._claim_idx[slot, x]
    sites, inv = np.unique(slot.astype(np.int64)*g.size+j, return_inverse=True)
    volumes = np.bincount(inv, weights=out[x])
    depths = volumes/g.area[sites % g.size]
    high = depths >= 10000.
    by_group = np.bincount(group, weights=out[hit], minlength=4)
    extreme = np.bincount(group[live], weights=out[x]*high[inv], minlength=4)
    rows = []
    for h in np.argsort(-depths)[:5]:
        k, cell = divmod(int(sites[h]), g.size)
        select = (inv == h)
        w = x[select]
        source = int(labels[w[out[w].argmax()]])
        rows.append(dict(plate=s.plates[k].id, site=cell, depth_m=float(depths[h]),
                         patch=int(sizes[source]), footprint=int(n[source]), source=source,
                         readers=len(w), volume_km3=float(volumes[h]/1e9),
                         old_m=float(s.plates[k].thick[cell]), source_km3=float(src[source]/1e9)))
    return dict(all_km3=(by_group/1e9).tolist(), extreme_km3=(extreme/1e9).tolist(),
                high=int(high.sum()), unread_km3=float(out[s.new_crust].sum()/1e9), top=rows)


def install(s, mode):
    metrics = {}
    update, spread, erode = s._update_rasters, s._spread_collision, s._erode
    nearest = comp.nearest_label
    def trace(dthick, idx, *args, **kw):
        sizes = patch_size(s.world['cont'], s.owner_slot, s.g.nbr)
        if mode == 'hold':
            metrics.update(postpone(s, sizes))
        debit = s.ledger['collision_out']
        sed = s.sed_ledger['collision_out']
        def measure(src):
            def capture(*a):
                nonlocal labels, distance
                labels, distance = nearest(*a)
                return labels, distance
            labels = distance = None
            with patch.object(comp, 'nearest_label', capture):
                out = spread(src)
            metrics.update(deposits(s, sizes, src, out, labels))
            metrics['crust_km3'] = (debit-s.ledger['collision_out'])/1e9
            metrics['sed_km3'] = (sed-s.sed_ledger['collision_out'])/1e9
            if mode in ('front', 'local', 'both', 'balanced', 'combined'):
                from front import pool_volume, local_volume, extremes
                rule = pool_volume if mode == 'front' else local_volume
                opts = dict(unread=s.new_crust) if mode in ('balanced', 'combined') else {}
                result, info = rule(s.g, s.owner_slot, s.world['cont'], src, out, labels, distance, **opts)
                metrics.update(info, **extremes(s, result))
                s.erosion_totals['collision_spread_m3'] += (abs(result-src).sum()-abs(out-src).sum())/2
                return result
            return out
        with patch.object(s, '_spread_collision', measure):
            update(dthick, idx, *args, **kw)
    def erosion(thick):
        metrics.clear()
        cut, dep = erode(thick)
        metrics.update(cut_m=float(-cut.min()), removal_km3=float(-np.sum(cut*s.g.area)/1e9),
                       excess_km3=float(np.maximum(s.z_last-8850, 0)@s.g.area/1e9))
        return cut, dep
    s._update_rasters = trace
    s._erode = erosion
    return metrics
