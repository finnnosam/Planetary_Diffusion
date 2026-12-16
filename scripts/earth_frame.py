"""Convert Müller directions to PALEOMAP for the initial inversion or an independent map comparison."""
from functools import lru_cache
import hashlib

import numpy as np


def add_frame_flag(parser):
    parser.add_argument('--relief-frame', choices=('africa', 'smooth'),
                        help='Experimental. Register the initial PALEOMAP ranks to Müller coordinates '
                             'using Africa alone or smoothed continental ties. Requires the PaleoAtlas v3 files.')


def atlas_path(mode):
    from planet_grid.paths import DATA
    atlas = DATA/'ScoteseAtlas208'
    names = ['PALEOMAP_PlateModel.rot']
    if mode == 'smooth':
        names.append('PALEOMAP_PlatePolygons.gpml')
    for name in names:
        if not (atlas/name).is_file():
            raise FileNotFoundError(f'Extract {name} from Scotese_PaleoAtlas_v3.zip into {atlas}')
    return atlas


def _hash(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def directions(g, continental, mode):
    """Sampling locations only. Preserve the original globe and height quantiles."""
    import pygplates as pg
    from scripts.historical_start import reconstruction
    if mode not in ('africa', 'smooth'):
        raise ValueError('Unknown PALEOMAP registration')
    atlas = atlas_path(mode)
    current, _ = reconstruction()
    path = atlas/'PALEOMAP_PlateModel.rot'
    paleo = pg.RotationModel(str(path))
    rotation = reference_rotation(current, paleo, 250)
    xyz = g.xyz@rotation.T
    meta = dict(method=mode, africa_matrix=rotation.tolist(), rotations_sha256=_hash(path))
    if mode == 'smooth':
        pair, target = matched(g, continental, atlas)
        ok = pair[:, 1] >= 0
        coverage = float(g.area[ok].sum()/g.area[continental].sum())
        if not coverage >= .75:
            raise ValueError('Insufficient continental ties to align the two reconstructions')
        xyz, width = continuous(g, xyz, target, ok)
        ratios = area_ratios(g, xyz)
        if not np.all(ratios > 0):
            raise ValueError('Initial relief mapping would reverse local orientation')
        meta.update(coverage=coverage, width_deg=width, minimum_ratio=float(ratios.min()),
                    maximum_ratio=float(ratios.max()), polygons_sha256=_hash(atlas/'PALEOMAP_PlatePolygons.gpml'))
    meta['directions_sha256'] = hashlib.sha256(np.ascontiguousarray(xyz)).hexdigest()
    return xyz, meta


def rigid_fit(source, target, area):
    """Return the proper rotation minimizing area-weighted squared chord distances."""
    if (source.shape != target.shape or source.shape != (area.size, 3) or area.ndim != 1
            or not np.all(np.isfinite(area) & (area > 0))
            or not all(np.allclose(np.linalg.norm(x, axis=1), 1., atol=1e-8, rtol=0.)
                       for x in (source, target))):
        raise ValueError('Expected paired unit directions with positive area')
    u, s, vt = np.linalg.svd((target.T*area)@source)
    if s[1] <= 1e-12*s[0]:
        raise ValueError('Insufficient independent directions for a rigid fit')
    if np.linalg.det(u@vt) < 0:
        u[:, -1] *= -1
    return u@vt


def _rotation(model, k, age=250):
    import pygplates as pg
    r = model.get_rotation(float(age), k, use_identity_for_missing_plate_ids=False)
    if r is None:
        return None
    return np.column_stack([(r*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])


def reference_rotation(muller, paleomap, age):
    """Map a Müller direction into the atlas at the same age, using the common Africa plate."""
    a, b = _rotation(muller, 701, age), _rotation(paleomap, 701, age)
    if a is None or b is None:
        raise ValueError(f'Missing Africa rotation at {age} Ma')
    return b@a.T


def comparison_maps(ages, relief):
    """Register atlas relief without reference to simulation data. Preserve native measurements."""
    import pygplates as pg
    from scripts.historical_start import reconstruction
    from scripts.earth_relief import sample

    model, _ = reconstruction()
    paleo = pg.RotationModel(str(atlas_path('africa')/'PALEOMAP_PlateModel.rot'))
    lat, lon = np.radians(np.meshgrid(np.arange(89.5, -90., -1), np.arange(-179.5, 180.), indexing='ij'))
    pts = np.stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)), -1).reshape(-1, 3)
    for t, z in zip(ages, relief, strict=True):
        if z.shape != (180, 360) or not np.isfinite(z).all():
            raise ValueError('Expected a finite one-degree Earth atlas')
        r = reference_rotation(model, paleo, t)
        angle = np.degrees(np.arccos(np.clip((np.trace(r)-1)/2, -1, 1)))
        if t == 0:
            np.testing.assert_allclose(r, np.eye(3), atol=1.e-10)
        yield (sample(z, pts@r.T).reshape(z.shape) if t else z.copy()), float(angle)


def matched(g, continental, atlas):
    """Find common points through present material coordinates, independent of height."""
    import pygplates as pg
    from planet_grid.paths import DATA
    from scripts.historical_start import reconstruction

    m, _ = reconstruction()
    p = pg.RotationModel(str(atlas/'PALEOMAP_PlateModel.rot'))
    static, = DATA.glob('Muller2019/*v2.0*/**/*StaticPlatePolygons.gpmlz')
    old = pg.PlatePartitioner(pg.FeatureCollection(str(static)), m, 250.)
    modern = pg.PlatePartitioner(pg.FeatureCollection(str(atlas/'PALEOMAP_PlatePolygons.gpml')), p, 0.)
    source = lru_cache(None)(lambda k: _rotation(m, k))
    target = lru_cache(None)(lambda k: _rotation(p, k))
    pair = np.full((g.size, 2), -1, dtype=int)
    xyz = np.full_like(g.xyz, np.nan)
    for i in np.flatnonzero(continental):
        block = old.partition_point(pg.PointOnSphere(*g.xyz[i]))
        if block is None:
            continue
        k = block.get_feature().get_reconstruction_plate_id()
        a = source(k)
        if a is None:
            continue
        point = a.T@g.xyz[i]
        dest = modern.partition_point(pg.PointOnSphere(*point))
        if dest is None:
            continue
        j = dest.get_feature().get_reconstruction_plate_id()
        b = target(j)
        if b is None:
            continue
        pair[i] = k, j
        xyz[i] = b@point
    return pair, xyz


def continuous(g, base, target, ok):
    """Smooth bounded chord corrections. Missing ties contribute zero displacement."""
    from planet_tectonics.mantle_flow import alm_l, point_alm, synthesis
    if not ok.any() or not np.isfinite(target[ok]).all():
        raise ValueError('Expected finite matched coordinates')
    delta = target[ok]-base[ok]
    chord = np.linalg.norm(delta, axis=1)
    order = np.argsort(chord)
    w = g.area[ok]
    median = chord[order[np.searchsorted(np.cumsum(w[order]), .5*w.sum())]]
    width = 2*np.arcsin(np.clip(.5*median, 0., 1.))
    if width == 0.:
        return base.copy(), 0.
    delta *= (median/np.maximum(chord, median))[:, None]
    # Spherical heat kernel. Truncate when the multiplier is below exp(-18)
    # or at the angular resolution of the cube faces.
    limit = min(2*g.n, int(np.ceil(6/width)))
    degree = alm_l(limit)
    kernel = np.exp(-.5*degree*(degree+1)*width**2)
    xyz = base.copy()
    for j in range(3):
        alm = point_alm(g.xyz[ok], delta[:, j]*w/g.radius**2, limit)
        xyz[:, j] += synthesis(alm*kernel, limit, g.xyz)
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
    return xyz, float(np.degrees(width))


def area_ratios(g, xyz):
    """Signed local area ratios on both triangles of each cube face cell."""
    def volumes(p):
        q = p[g.node_of_entry].reshape(6, g.n+1, g.n+1, 3)
        a, b, c, d = q[:, :-1, :-1], q[:, :-1, 1:], q[:, 1:, 1:], q[:, 1:, :-1]
        return np.stack([np.sum(a*np.cross(b, c), axis=-1), np.sum(a*np.cross(c, d), axis=-1)])
    return volumes(xyz)/volumes(g.xyz)
