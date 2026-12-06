"""Contour lengths of plate boundaries on the cube-sphere graph, numpy only.

A node count overstates a line by a factor that depends on its direction and its roughness at node scale (8
neighbours: a diagonal boundary has two nodes per side per diagonal step). Here each plate's mask, smoothed by a
Gaussian of SMOOTH_CELLS cells on every face chart (marching squares on the raw 0/1 mask still zigzags: +5-9%), is
contoured at 0.5 (marching squares); the contour vertices are mapped to the sphere and the great-circle segment
lengths summed. Each boundary is traced once from each side. Used by planet_reviews.boundary_lengths (the review) and
by the plate layer's speed law (PARAMS boundary_length 'contour', planet_tectonics.motion).
"""
import numpy as np

from planet_grid import cube
from planet_grid import fields

SMOOTH_CELLS = 1.   # great circles at n = 217: within 0.0-0.8% of 2 pi R (0.7 cells: +1-2%, none: +5-9%)
SIDE_CELLS = .75    # the node read on each side of a segment lies this many node spacings off its midpoint


def _smooth(a, sigma):
    """Separable Gaussian filter (edge values repeated), numpy only."""
    r = int(np.ceil(4*sigma))
    k = np.exp(-.5*(np.arange(-r, r+1)/sigma)**2); k /= k.sum()
    for ax in (0, 1):
        pad = [(0, 0), (0, 0)]; pad[ax] = (r, r)
        b = np.pad(a, pad, mode='edge')
        a = sum(k[i]*np.take(b, np.arange(i, i+a.shape[ax]), axis=ax) for i in range(2*r+1))
    return a


def _march(f, level=.5, cells=False):
    """Marching squares on a 2-D array: (M, 2, 2) segment end points in (row, col), unordered. Saddles are split by
    the cell-centre mean. cells=True also returns each segment's cell, (M, 2) top-left (row, col)."""
    v00, v01, v10, v11 = f[:-1, :-1], f[:-1, 1:], f[1:, :-1], f[1:, 1:]
    r, c = np.mgrid[:f.shape[0]-1, :f.shape[1]-1].astype(np.float64)
    def cross(va, vb):
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.clip((level-va)/(vb-va), 0, 1)
    # edges: top (00-01), right (01-11), bottom (10-11), left (00-10)
    pts = [np.stack((r, c+cross(v00, v01)), -1), np.stack((r+cross(v01, v11), c+1), -1),
           np.stack((r+1, c+cross(v10, v11)), -1), np.stack((r+cross(v00, v10), c), -1)]
    hit = [(v00 > level) != (v01 > level), (v01 > level) != (v11 > level), (v10 > level) != (v11 > level),
           (v00 > level) != (v10 > level)]
    n = sum(h.astype(int) for h in hit)
    out = []
    two = n == 2
    idx = [np.flatnonzero(h[two]) for h in hit]
    sel = np.stack([h[two] for h in hit], -1)                    # (M, 4) which edges are crossed
    P = np.stack([q[two] for q in pts], 1)                       # (M, 4, 2)
    order = np.argsort(~sel, axis=1, kind='stable')[:, :2]       # the two crossed edges
    out.append(np.take_along_axis(P, order[:, :, None], 1))
    rc = [np.stack((r[two], c[two]), -1)]
    four = n == 4
    if four.any():
        P4 = np.stack([q[four] for q in pts], 1)
        centre = (v00+v01+v10+v11)[four]/4 > level
        up = (v00[four] > level) == centre                       # corner 00 joins the centre: cut corners 01 and 10
        a = np.where(up[:, None, None], P4[:, [0, 1]], P4[:, [0, 3]])
        b = np.where(up[:, None, None], P4[:, [2, 3]], P4[:, [1, 2]])
        out += [a, b]
        rc += [np.stack((r[four], c[four]), -1)]*2
    if cells:
        return np.concatenate(out), np.concatenate(rc).astype(np.int64)
    return np.concatenate(out)


def segments(g, plate_id):
    """All boundary segments: (M, 2, 3) unit-vector end points, each boundary traced once from each side."""
    n = g.n
    ids = g.to_cube(np.asarray(plate_id))
    out = []
    for f in range(6):
        chart = ids[f]
        for k in np.unique(chart):
            s = _march(_smooth((chart == k).astype(np.float64), SMOOTH_CELLS))
            if len(s):
                out.append(cube.directions(f, s[..., 0], s[..., 1], n))
    return np.concatenate(out) if out else np.zeros((0, 2, 3))


def arc_len(seg, radius):
    a, b = seg[:, 0], seg[:, 1]
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum('ij,ij->i', a, b))*radius



def plate_lengths(g, plate_id, flags):
    """Per plate and per flag, the contour length (m) of the plate's own boundary beside its own flagged nodes. Each
    plate's smoothed mask is contoured on every face chart (as segments()); that contour is the plate's boundary,
    traced once from its side. Each segment is read at the plate's own node among the four corners of its marching-
    squares cell, the one nearest the segment's midpoint, and its length goes to every flag that node carries.
    Segments whose cell has no corner on the plate (rare: a smoothed hole) are not booked. plate_id: (N,) non-negative
    ints; flags: list of (N,) bool arrays. Returns (len(flags), plate_id.max()+1)."""
    pid = np.asarray(plate_id)
    K = int(pid.max())+1
    n, side = g.n, g.n+1
    ids = g.to_cube(pid)
    F = np.stack([np.asarray(f, bool) for f in flags], 1)                  # (N, len(flags))
    out = np.zeros((len(flags), K))
    corners = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    for f in range(6):
        chart = ids[f]
        for k in np.unique(chart):
            s, rc = _march(_smooth((chart == k).astype(np.float64), SMOOTH_CELLS), cells=True)
            if not len(s):
                continue
            L = arc_len(cube.directions(f, s[..., 0], s[..., 1], n), g.radius)
            mid = s.mean(1)                                                 # (M, 2) chart (row, col)
            cr = rc[:, None, :]+corners[None]                               # (M, 4, 2)
            d = ((cr-mid[:, None, :])**2).sum(-1)
            d = np.where(chart[cr[..., 0], cr[..., 1]] == k, d, np.inf)
            j = np.argmin(d, 1)
            ok = np.isfinite(d[np.arange(len(j)), j])
            c = cr[np.arange(len(j)), j][ok]
            node = g.node_of_entry[f*side*side+c[:, 0]*side+c[:, 1]]
            out[:, k] += (L[ok, None]*F[node]).sum(0)
    return out
