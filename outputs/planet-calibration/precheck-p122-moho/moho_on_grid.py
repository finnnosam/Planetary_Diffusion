"""Independent Moho estimates on the n = 217 cube (for Astra's tests 1 and 3, journal 169), read from data/moho/ (the
user's downloads of 28 Nov; see planet_earth.manifest). Run from the repo root:

  .venv\\Scripts\\python.exe -I outputs\\planet-calibration\\precheck-p122-moho\\moho_on_grid.py

Writes outputs/planet-reference/moho-independent-n217.npz: per source the node mean Moho depth (km, NaN where the
source has nothing) and the count of source cells or points behind it.
  usgs_na    USGS composite, US and Canada (Shen & Ritzwoller 2016; Zhang et al. 2019; Schetselaar & Snyder 2017), 0.25 deg
  usgs_au    USGS grid of Australia (AusMoho, Kennett et al. 2011), 0.1 deg
  grad_eu    European Plate (Grad, Tiira & ESC WG 2009), 0.1 deg, with its uncertainty; masked outside 28-86 N, 40 W-70 E
             (the authors' reliable area)
  ausmoho_pts  AusMoho's measured points (refraction, reflection, receiver functions; Moho-points19), node means; the
             interpolated products in that archive (H-aitken, H-am17) are left out
  alps_rf    receiver-function Moho depths beneath the Alps (moho_depths_all.csv), node means
  szwillus   Szwillus et al. 2019, kriged USGS GSC (active-source seismic), 1 deg, read at the cell holding each node,
             with its uncertainty (shares source data with CRUST1.0: a cross-check, not independent)
The reference level (below sea level or below the surface) is not stated alike by every source; it is kept as given
(Szwillus: from 0, i.e. sea level) and settled in the reading rule that uses it. Gridded sources: every source cell
with data goes to its nearest node, and the node takes the cos-latitude-weighted mean."""
from pathlib import Path

import numpy as np
import rasterio

from planet_grid import fields
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere

M = DATA/'moho'
g = CubeSphere(217)
n = g.size
lat_n = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon_n = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))


def xyz(lon, lat):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack((np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)), 1)


def to_nodes(lon, lat, v, w=None):
    ok = np.isfinite(v)
    lon, lat, v = lon[ok], lat[ok], v[ok]
    w = np.cos(np.radians(lat)) if w is None else w[ok]
    k = fields.nearest_nodes(g, xyz(lon, lat))
    s = np.bincount(k, weights=w*v, minlength=n); c = np.bincount(k, weights=w, minlength=n)
    cnt = np.bincount(k, minlength=n)
    return np.where(c > 0, s/np.where(c > 0, c, 1.), np.nan), cnt


def raster(f, mask=None):
    with rasterio.open(f) as r:
        a = r.read(1).astype(np.float64)
        if r.nodata is not None:
            a[a == r.nodata] = np.nan
        a[np.abs(a) > 1e6] = np.nan
        rows, cols = np.indices(a.shape)
        xs, ys = rasterio.transform.xy(r.transform, rows.ravel(), cols.ravel())
    lon, lat, v = np.asarray(xs), np.asarray(ys), a.ravel()
    if mask is not None:
        v = np.where(mask(lon, lat), v, np.nan)
    return to_nodes(lon, lat, v)


out = {}
out['usgs_na'], out['usgs_na_n'] = raster(M/'usgs_na_au'/'GeophysicsMoho_USCanada_x'/'USCanada_Moho.tif')
out['usgs_au'], out['usgs_au_n'] = raster(M/'usgs_na_au'/'GeophysicsMoho_Australia_x'/'GeophysicsMoho_Australia.tif')
eu = lambda lo, la: (la >= 28) & (la <= 86) & (lo >= -40) & (lo <= 70)
out['grad_eu'], out['grad_eu_n'] = raster(M/'europe_grad2009'/'x'/'Europe_moho_depth_2007.grd', eu)
out['grad_eu_unc'], _ = raster(M/'europe_grad2009'/'x'/'Europe_moho_uncertainty_2007.grd', eu)
pts = []
for f in sorted((M/'ausmoho'/'points_x'/'Moho-points19').glob('H-*.xyz')):
    if f.stem in ('H-aitken', 'H-am17'):
        continue
    for line in f.read_text(encoding='latin1').splitlines():
        p = line.split()
        if len(p) >= 4:
            try:
                la, lo, h = float(p[-4]), float(p[-3]), float(p[-2])
            except ValueError:
                continue
            pts.append((lo, la, h, float(p[-1])))
P = np.array(pts)
out['ausmoho_pts'], out['ausmoho_pts_n'] = to_nodes(P[:, 0], P[:, 1], P[:, 2], np.ones(len(P)))
# journal 172: the points' own uncertainty kept (inverse-variance weighted node mean beside the plain mean)
out['ausmoho_pts_w'], _ = to_nodes(P[:, 0], P[:, 1], P[:, 2], 1./np.maximum(P[:, 3], .1)**2)


def sam_points():
    """Rivadeneyra-Vera et al. 2019's South America files (journal 173): ID lon lat elev(m) H(km) dH(km) ...; the first
    line(s) are headers; elev is the station's, so H is read as thickness below the station (receiver functions)."""
    rows = []
    for f in sorted((M/'sam_rivadeneyra2019').glob('*.dat')):
        for line in f.read_text(encoding='latin1').splitlines():
            p = line.split()
            if len(p) < 6:
                continue
            try:
                lo, la, el, h, dh = (float(x) for x in p[1:6])
            except ValueError:
                continue
            rows.append((lo, la, el, h, dh))
    return np.array(rows)


R = sam_points()
out['sam_pts'], out['sam_pts_n'] = to_nodes(R[:, 0], R[:, 1], R[:, 3], np.ones(len(R)))
out['sam_pts_w'], _ = to_nodes(R[:, 0], R[:, 1], R[:, 3], 1./np.maximum(R[:, 4], .1)**2)
out['sam_pts_elev'], _ = to_nodes(R[:, 0], R[:, 1], R[:, 2], np.ones(len(R)))
out['sam_grid'], out['sam_grid_n'] = raster(M/'sam_rivadeneyra2019'/'Moho_SAm_Rivadeneyra_etal_JGR_v2019Mar25.grd')
TX = M/'Tibet_He2014'/'x'
T2 = np.loadtxt(TX/'GJI-14-0450L_TableS2'/'GJI-14-0450L_Table S2.txt', skiprows=1)       # lat lon Moho Vp/Vs
out['china_pts'], out['china_pts_n'] = to_nodes(T2[:, 1], T2[:, 0], T2[:, 2], np.ones(len(T2)))
T3 = np.genfromtxt(TX/'GJI-14-0450L_TableS3'/'GJI-14-0450L_Table S3.txt')                  # lon lat Moho, 0.5 deg
out['china_grid'], out['china_grid_n'] = to_nodes(T3[:, 0], T3[:, 1], T3[:, 2])
A = np.loadtxt(M/'alps_rf'/'moho_depths_all.csv', delimiter=',', skiprows=1)
out['alps_rf'], out['alps_rf_n'] = to_nodes(A[:, 0], A[:, 1], A[:, 2], np.ones(len(A)))
S = np.loadtxt(M/'szwillus2019'/'jgrb53251-sup-0003-data_set_si-s03.txt', encoding='latin1')
nlat, nlon = np.unique(S[:, 1]).size, np.unique(S[:, 0]).size
H, U = S[:, 2].reshape(nlat, nlon), S[:, 3].reshape(nlat, nlon)      # latitude-major, as the compgeolab reader
lat_s, lon_s = S[:, 1].reshape(nlat, nlon)[:, 0], S[:, 0].reshape(nlat, nlon)[0, :]
if lat_s[0] > lat_s[-1]:
    H, U, lat_s = H[::-1], U[::-1], lat_s[::-1]
order = np.argsort(lon_s % 360)
H, U, lon0 = H[:, order], U[:, order], (lon_s % 360)[order]
step = float(lon0[1]-lon0[0])
li = np.clip(np.round((lon_n % 360-lon0[0])/step).astype(int) % lon0.size, 0, lon0.size-1)   # cell centres
lj = np.clip(np.round((lat_n-lat_s[0])/step).astype(int), 0, lat_s.size-1)
out['szwillus'], out['szwillus_unc'] = H[lj, li], U[lj, li]
f = OUTPUTS/'planet-reference'/'moho-independent-n217.npz'
np.savez_compressed(f, **{k: np.asarray(v, np.float32 if not k.endswith('_n') else np.int32) for k, v in out.items()})
print('wrote', f)
for k in ('usgs_na', 'usgs_au', 'grad_eu', 'ausmoho_pts', 'ausmoho_pts_w', 'alps_rf', 'sam_pts', 'sam_grid', 'china_pts', 'china_grid', 'szwillus'):
    v = out[k]; ok = np.isfinite(v)
    print(f'{k:12} nodes {ok.sum():6d} ({100*g.area[ok].sum()/g.area.sum():5.2f}% of the globe); depth p10/p50/p90 '
          f'{np.nanpercentile(v, 10):5.1f} / {np.nanpercentile(v, 50):5.1f} / {np.nanpercentile(v, 90):5.1f} km')
print(f'AusMoho points used: {len(P)}; Alps points: {len(A)}; South America points: {len(R)}; China stations: {len(T2)}, grid cells {np.isfinite(T3[:, 2]).sum()}; Szwillus grid {lat_s.size} x {lon_s.size}, step {step} deg, '
      f'latitudes {lat_s[0]} ... {lat_s[-1]}')
