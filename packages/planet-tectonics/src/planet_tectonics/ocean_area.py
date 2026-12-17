"""Ocean surface represented by plate raster sites at the start of a step."""
import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.jit import njit


def claim_rule(sim):
    """Local contacts and incoming crossings need measured sites from the first step.

    The crossing policy belongs to the driver, like its motion domains. Preserve
    the shared Earth Start parameters and the policy of restored checkpoints.
    """
    if getattr(sim, 'crossing_rule', None) == 'incoming' or sim.p['claim_rule'] == 'local':
        return 'footprint'
    return sim.p['claim_rule']


def exclude_corotation(pl, hidden, slots, omega):
    """A conflict between co-moving grids sweeps no new ocean.

    Test the material winner, before increasing the burial counter.
    A previously buried site's debit is already frozen. Do not change
    the masks or invalidate a real crossing as a plate slows down.
    """
    i = np.flatnonzero(hidden & ~pl.cont & (pl.under == 0))
    if i.size:
        same = (omega[slots[i]] == pl.axis*pl.speed).all(1)
        pl.ocean_m2[i[same]] = 0.


@njit(cache=True)
def partition(nbr, area, samples, ocean, xyz, centers):
    """Partition each ocean cell once in physical space, independent of grid IDs.

    Bucket sites by their projected centers. Use only the local one-ring
    stencil, as for virtual ocean reads. Leave unsupported ocean explicit
    rather than assigning it to a distant plate across a real gap.
    """
    head = np.full(area.size, -1, np.int64)
    link = np.empty(centers.size, np.int64)
    for i in range(centers.size):
        cell = centers[i]
        link[i] = head[cell]
        head[cell] = i
    represented = np.zeros(centers.size)
    missing = 0.
    for w in ocean:
        # One world sample has one owner, even when several raster
        # centers land in this cell or one site wins in multiple cells.
        for q in range(samples.shape[1]):
            point = samples[w, q]
            best = np.inf
            take = -1
            for j in range(-1, nbr.shape[1]):
                cell = w if j == -1 else nbr[w, j]
                if cell < 0:
                    continue
                i = head[cell]
                while i >= 0:
                    d = ((point[0]-xyz[i, 0])**2 + (point[1]-xyz[i, 1])**2 + (point[2]-xyz[i, 2])**2)
                    if d < best:
                        best = d
                        take = i
                    i = link[i]
            if take >= 0:
                represented[take] += area[w]/samples.shape[1]
            else:
                missing += area[w]/samples.shape[1]
    return represented, missing


def represented_reads(parts, reads, area, surface):
    """Reserve virtual seam cells for the exposed site actually read.

    Some seams span more than the partition's one-ring stencil. Retired,
    buried or otherwise lost donors fall back to the ordinary partition.
    """
    credit = np.zeros(sum(len(sites) for _, sites in parts))
    remaining = surface.copy()
    offset = 0
    for pl, sites in parts:
        if sites.size and pl.id in reads:
            cells, donors = reads[pl.id]
            j = np.searchsorted(sites, donors)
            ok = remaining[cells] & (j < sites.size) & (sites[j.clip(max=sites.size-1)] == donors)
            if ok.any():
                w = cells[ok]
                np.add.at(credit, offset+j[ok], area[w])
                remaining[w] = False
        offset += sites.size
    return credit, remaining


def measure(sim):
    """Recompute exposed footprints after transfers, before the next rotation.

    A hidden site's last exposed area stays frozen on the material raster
    until consumption or re-exposure. A restart predating the area field
    has only nominal areas for its already hidden columns.
    """
    g = sim.g
    ocean = ~sim.world['cont']
    parts, points = [], []
    inherited = hidden = 0.
    for pl in sim.plates:
        live = np.flatnonzero(pl.mask & ~pl.cont)
        buried = pl.under[live] > 0
        if not hasattr(pl, 'ocean_m2'):
            pl.ocean_m2 = np.zeros(g.size)
            old = live[buried]
            pl.ocean_m2[old] = g.area[old]
            inherited += g.area[old].sum()
        hidden += pl.ocean_m2[live[buried]].sum()
        exposed = live[~buried]
        parts.append((pl, exposed))
        points.append(g.xyz[exposed] @ pl.Q.T)
    xyz = np.concatenate(points)
    centers = nearest_nodes(g, xyz)
    reads = getattr(sim, '_seam_reads', None)
    remaining = ocean
    if reads:
        credit, remaining = represented_reads(parts, reads, g.area, ocean)
    a, residual = partition(g.nbr, g.area, sim._sub_points(), np.flatnonzero(remaining), xyz, centers)
    if reads:
        a += credit
    offset = 0
    for pl, exposed in parts:
        pl.ocean_m2[exposed] = a[offset:offset+exposed.size]
        offset += exposed.size
    nominal = np.concatenate([g.area[i] for _, i in parts])
    sim.ocean_coverage = dict(world_m2=float(g.area[ocean].sum()), exposed_m2=float(a.sum()),
                              missing_m2=float(residual), inherited_m2=float(inherited),
                              hidden_m2=float(hidden), nominal_m2=float(nominal.sum()),
                              exposed_sites=int(a.size), unread=int((a == 0).sum()),
                              larger_than_two=int((a > 2*nominal).sum()))
