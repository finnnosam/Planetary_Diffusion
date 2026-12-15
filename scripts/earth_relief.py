"""Infer an initial crystalline crust from one historical height distribution.

PALEOMAP and Müller are in different frames. Use relative ranks within
continental material and the global area quantiles. Optional reference_xyz
maps the sampling directions into the relief frame. The optional coastline
experiment runs before inversion and changes the initial material mask.
No reconstructed elevation is added to an evolving surface.
"""
import json

import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_landscape.graph_landscape import distance_to, priority_flood
from planet_reviews.atlas_terrain import weights
from planet_tectonics.crust_kernels import quantile_map
from planet_tectonics.graphops import components, nearest_label


def add_coast_flag(parser):
    parser.add_argument('--reconcile-coasts', nargs='?', const='full', choices=('full', 'motion', 'attached'),
                        help='Experimental. Exchange crust using 250 Ma relief. Use motion to screen '
                             'for projected collisions, or attached to also require a dry connection '
                             'to existing continental crust on the same plate.')


def coast_label(fit):
    if not fit:
        return 'Original coasts'
    if fit.get('method') == 'attached':
        return 'Connected coast extensions'
    return 'Coasts with collision check' if fit.get('method') == 'motion' else 'Experimental coasts'


def detached_additions(g, owner, continental, z, risk):
    """Reject whole dry patches with no existing dry continent on their plate.

    An excluded addition cannot bridge two patches. Already dry continental
    sites remain continental when the area exchange removes submerged sites.
    """
    seed = continental & (z > 0)
    candidate = ~continental & (z > 0) & ~risk
    edges = np.where(owner[g.nbr] == owner[:, None], g.nbr, -1)
    labels = components(seed | candidate, edges)
    return candidate & ~np.isin(labels, np.unique(labels[seed]))


def collision_risk(g, owner, velocity, continental, z):
    """Flag additions that compete for ground under the initial Euler vectors.

    Track original centres through the ten one-Myr replay steps. In another
    plate's frame, original continents take priority, then higher dry sites.
    All comparisons use the initial masks, independent of traversal order.
    """
    if (z.shape != (g.size,) or not np.isfinite(z).all()
            or continental.shape != z.shape or continental.dtype != bool):
        raise ValueError('Expected continental mask and sampled relief on the native grid')
    velocity = np.asarray(velocity, dtype=float)
    if (owner.shape != (g.size,) or owner.dtype.kind not in 'iu' or velocity.ndim != 2
            or velocity.shape[1] != 3 or not np.isfinite(velocity).all()
            or owner.min() < 0 or owner.max() >= len(velocity)):
        raise ValueError('Expected initial plate indices and finite Euler vectors')
    sites = np.flatnonzero(~continental & (z > 0))
    risk = np.zeros(g.size, bool)
    if not sites.size:
        return risk
    speed = np.linalg.norm(velocity, axis=1)
    plate = owner[sites]
    moved = np.empty((len(sites), 3))
    for step in range(1, 11):
        # cm/yr to radians over the interval. Row vectors rotate by Q.T.
        q = [rotation(v, s*step*1e4/g.radius) if s else np.eye(3)
             for v, s in zip(velocity, speed, strict=True)]
        for k, matrix in enumerate(q):
            own = plate == k
            moved[own] = g.xyz[sites[own]]@matrix.T
        for k, matrix in enumerate(q):
            other = nearest_nodes(g, moved@matrix)
            competing = (plate != k) & (owner[other] == k)
            higher = (z[other] > z[sites]) | ((z[other] == z[sites]) & (k < plate))
            risk[sites] |= competing & (continental[other] | higher)
    return risk


def reconcile_coasts(g, ages, reference, margin=np.inf, *, protect=None):
    """Exchange equal areas of conflicting crust before constructing the plates.

    A dry reconstruction over dated ocean is a hypothesis about continental
    extent. Keep total continental area and the ages of all surviving ocean.
    Distances are along the native graph and can cross plate boundaries.
    """
    validate_reference(reference)
    if ages.shape != (g.size,) or np.isinf(ages).any() or (ages < 0).any():
        raise ValueError('Expected one ocean age or NaN per node')
    z = sample(reference, g.xyz)
    c = np.isnan(ages)
    added = ~c & (z > 0)
    if protect is not None:
        if protect.shape != ages.shape or protect.dtype != bool:
            raise ValueError('Expected a boolean protection mask on the native grid')
        added &= ~protect
    if np.isfinite(margin):
        added &= distance_to(c, g.nbr, g.dist, margin) <= margin
    sources = np.where(~c & ~added, np.arange(g.size), -1)
    donor, distance = nearest_label(sources, g.nbr, g.dist)
    budget = g.area[added].sum()
    order = np.flatnonzero(c & (z <= 0) & (distance <= margin))
    order = order[np.argsort(z[order], kind='stable')]
    prefix = np.r_[0., np.cumsum(g.area[order])]
    if budget > prefix[-1] or not (~c & ~added).any():
        raise ValueError('Not enough submerged area to reconcile coastlines')
    removed = order[:np.argmin(abs(prefix-budget))]
    result = ages.astype(float, copy=True)
    result[added] = np.nan
    result[removed] = ages[donor[removed]]
    area = g.area[removed]
    meta = dict(added_km2=budget/1e6, removed_km2=area.sum()/1e6,
                discarded_ocean_pct=100*budget/g.area[~c].sum(),
                mean_fill_km=float(np.average(distance[removed], weights=area)/1000) if len(removed) else 0.,
                max_fill_km=distance[removed].max(initial=0.)/1000)
    return result, meta


def validate_reference(reference):
    if (reference.ndim != 2 or reference.shape[1] != 2*len(reference)
            or not np.isfinite(reference).all() or not reference.min() < 0 < reference.max()):
        raise ValueError('Expected a finite 2:1 reconstruction with land and ocean')


def continental_heights(rank, area, globe_area, reference):
    """Give continental material the upper part of the global height distribution."""
    validate_reference(reference)
    v = reference.ravel()
    order = np.argsort(v)
    a = np.broadcast_to(weights(len(reference)), reference.shape).ravel()[order]
    # Cumulative probability conditional on belonging to the top continental fraction.
    q = 1.-(np.cumsum(a[::-1])[::-1]-.5*a)/a.sum()*globe_area/area.sum()
    return quantile_map(rank, area, q=q, target=v[order])


def adjust(thickness, error, p):
    """Invert one local correction, holding nonlocal deflection fixed.

    The solver supports thinning locally. Thickened crust contributes its
    full height before deflection. Work in height units through the join.
    """
    ref = p['cont_ref_thick_m']
    rise = 1.-p['rho_crust']/p['rho_mantle']
    x = thickness-ref
    # Submerged thinning is amplified by the water load. Use the wet
    # derivative for thin cells to avoid oscillation around the waterline.
    wet = 1.-p['rho_water']/p['rho_mantle']
    height = np.where(x < 0, rise*x, x)+np.where(x < 0, wet*error, error)
    return np.clip(ref+np.where(height < 0, height/rise, height),
                   p['ocean_thick_m'], p['eclogite_thick_m'])


def sample(reference, xyz):
    """Bilinear centre sampling with periodic longitude and constant polar caps."""
    n = len(reference)
    y = np.clip(np.arccos(xyz[:, 2].clip(-1, 1))*n/np.pi-.5, 0, n-1)
    x = np.arctan2(xyz[:, 1], xyz[:, 0])*n/np.pi+n-.5
    i, j = np.floor(y).astype(int), np.floor(x).astype(int)
    u, v = y-i, x-j

    def row(k):
        return (1-v)*reference[k, j%(2*n)]+v*reference[k, (j+1)%(2*n)]

    return (1-u)*row(i)+u*row(np.minimum(i+1, n-1))


def _reference_columns(sim):
    g, w, p = sim.g, sim.world, sim.p
    if (sim.t != -250 or not p['thinning_local_isostasy'] or p['thickening_local_isostasy']
            or p['water_load_rule'] != 'displaced' or p['water_volume_km3'] is None):
        raise ValueError('Expected the initial Earth Start reference physics')
    return w['cont'], g.area[w['cont']]


def infer(sim, reference, *, drainage=False, spatial=False, reference_xyz=None):
    """Solve the reference physics on untouched initial columns. Return material and diagnostics."""
    g, w = sim.g, sim.world
    c, a = _reference_columns(sim)
    bare = sim.surface(sed=np.where(c, 0., w['sed']))[0]
    rank = bare[c]
    if drainage:
        spill = priority_flood(bare, ~c, c, g.nbr, 0.)
        rank = np.argsort(np.lexsort((rank, spill[c])))
    if reference_xyz is not None:
        reference_xyz = np.asarray(reference_xyz)
        if (not spatial or reference_xyz.shape != g.xyz.shape
                or not np.allclose(np.linalg.norm(reference_xyz, axis=1), 1., rtol=0., atol=1e-8)):
            raise ValueError('Expected a unit sampling direction per grid node for spatial inversion')
    if spatial:
        xyz = g.xyz if reference_xyz is None else reference_xyz
        rank = np.argsort(np.lexsort((rank, sample(reference, xyz[c]))))
    goal = continental_heights(rank, a, g.area.sum(), reference)
    return _solve(sim, c, a, goal)


def infer_aligned(sim, elevation_m):
    """Use native node heights when the mask and topography share a frame (modern control)."""
    c, a = _reference_columns(sim)
    if elevation_m.shape != c.shape or not np.isfinite(elevation_m[c]).all():
        raise ValueError('Expected one height per node, finite on continental crust')
    return _solve(sim, c, a, elevation_m[c])


def _solve(sim, c, a, goal):
    p, original = sim.p, sim.world['thick']
    thick = original.copy()
    initial = sim.sea_level
    try:
        # The modern ETOPO control needs 83 iterations at n217.
        for i in range(120):
            z, _, sea = sim.surface(thick)
            error = goal-z[c]
            rms = float(np.sqrt(np.average(error**2, weights=a)))
            change = adjust(thick[c], error, p)
            delta = abs(sea-sim.sea_level)
            sim.sea_level = sea
            if delta < .01 and np.max(abs(change-thick[c])) < 1.:
                break
            thick[c] = change
        else:
            raise ValueError('Earth Start thickness inversion did not converge')
        meta = dict(iterations=i+1, rms_m=rms, sea_m=sea, sea_change_m=delta, min_m=thick[c].min(),
                    max_m=thick[c].max(), target_min_m=goal.min(), target_max_m=goal.max(),
                    volume_change_pct=100*((a@thick[c])/(a@original[c])-1),
                    bound_pct=100*a[(thick[c] == p['ocean_thick_m']) |
                                    (thick[c] == p['eclogite_thick_m'])].sum()/a.sum())
        return thick, meta
    finally:
        sim.sea_level = initial


def install(sim, thick, sea):
    """Rebuild the real plate columns and solve the surface before the first step."""
    if sim.t != -250 or any(not np.array_equal(pl.Q, np.eye(3)) for pl in sim.plates):
        raise ValueError('Only valid before initial plate motion')
    if thick.shape != (sim.g.size,) or not np.isfinite(thick).all() or thick.min() <= 0 or not np.isfinite(sea):
        raise ValueError('Invalid inferred Earth Start columns')
    for pl in sim.plates:
        pl.thick[pl.cont] = thick[pl.cont]
    sim.compose_from_plates()
    sim.sea_level = sea
    sim.commit_surface()


def save(out, thick, fit):
    """Share a single reference inversion across members and velocity perturbations."""
    with (out/'relief.npz').open('xb') as f:
        np.savez_compressed(f, thick=thick, diagnostics=json.dumps(fit, allow_nan=False))


def restore(out, sim):
    with np.load(out/'relief.npz', allow_pickle=False) as d:
        fit = json.loads(str(d['diagnostics']))
        install(sim, d['thick'], fit['sea_m'])
    return fit
