"""Pass 127 (journal 180): the column law on Earth's columns with CRUST1.0's own layered crystalline density in place of
the uniform 2,830 kg/m^3 crust and 'pressure' densification. Everything else as pass 123 (test2_terms.py): p5c's mask,
ETOPO less the air-loaded VD2020 field, compacted CRUST1.0 sediment, SL2013sv L capped at 177.74 km, 1 degree cells,
instrumented slopes on the independent Moho sets, 5 degree block bootstrap. Static. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p127-layers\\layered_law.py

Needs data/crust1/crust1.0/crust1.bnds, crust1.rho (journal 176) and outputs/planet-reference/moho-independent-n217.npz."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Poly

from planet_grid.sphere_graph import CubeSphere
from planet_grid.sphere_flexure import SphereFlexure
from planet_grid.paths import DATA, OUTPUTS
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics import mantle_flow as mf
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column, _solid_thickness
from planet_tectonics.lithosphere import _hoggard_on, LAMB_REF_KM, LAMB_K_M_PER_KM, OCEANIC_TYPES
from planet_tectonics.deep_crust import densified_mass
sys.path.insert(0, str(Path('outputs/planet-calibration/precheck-p101-degree').resolve()))
from earth_degree_corr import vd2020_alm, LMAX

L_TOP = 177.74
NB = 1000
rng = np.random.default_rng(127)
g = CubeSphere(217); a = g.area
rm, rc, rw = P['rho_mantle'], P['rho_crust'], P['rho_water']
TREF = P['cont_ref_thick_m']
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
cell = r*360+c
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
Bd = np.loadtxt(DATA/'crust1'/'crust1.0'/'crust1.bnds')
Rh = np.loadtxt(DATA/'crust1'/'crust1.0'/'crust1.rho')
hl = (-np.diff(Bd, axis=1))[:, 5:8]*1e3                     # the three crystalline layers, m, per CRUST1.0 cell
rl = Rh[:, 5:8]*1e3                                          # their densities, kg/m^3
r9 = Rh[:, 8]*1e3                                            # below the Moho
L = _hoggard_on(g, lat, lon, DATA)
z = np.load(OUTPUTS/'planet-reference'/'earth-n217.npz')['elevation_m'].astype(float)
dyn = mf.synthesis(vd2020_alm(False, True), LMAX, g.xyz)*2300./3300.
cont_type = ~np.isin(tn, OCEANIC_TYPES)
cont = cont_type & (T >= 20e3) & ~ice_mask(g) & np.isfinite(L) & (z > 0)
obs_n = z-dyn
Tc0 = T-S
Mc = (hl*rl).sum(1)[cell]                                   # crystalline column mass per area, kg/m^2
Tl = hl.sum(1)[cell]
print(f'check: CRUST1.0 crystalline layers against crsthk - sedthk on the mask: max |difference| '
      f'{np.abs(Tl-Tc0)[cont].max():.2e} m')
b = Tl-Mc/rm                                                 # buoyant height of the crystalline column (m)
b9 = Tl-Mc/r9[cell]                                          # the same against CRUST1.0's own sub-Moho density
ref = cont & (Tc0 >= 37e3) & (Tc0 < 39e3)
b_ref = float(np.median(b[ref])); b9_ref = float(np.median(b9[ref]))
M_ref = rm*(TREF-b_ref)                                      # so that the flexed law's Airy limit is b - b_ref
print(f'reference column (37-39 km, median): buoyant height {b_ref:.0f} m, mass {M_ref:.4g} kg/m2 '
      f'(mean density {M_ref/TREF:.0f} kg/m3 at {TREF/1e3:.0f} km)')
solid = _solid_thickness(S, P['phi0_continent'], P['compaction_c_continent_per_km'])
sh, smd, smw = sediment_column(solid, np.ones(g.size, bool), P)
fdry = SphereFlexure.for_graph(g, P['te_m'], rho_load=1., rho_mantle=rm)
fwet = SphereFlexure.for_graph(g, P['te_m'], rho_load=1., rho_mantle=rm-rw)


def flexed(own, load_thick, loadmass, thick_part):
    """The model's flexed continental column (surface.elevation, water_load_rule 'column', sea at 0), given each node's
    own local level `own`, the thickened part's height `load_thick` and mass `loadmass` on the plate."""
    one = cont_type
    wet_col = one & (own+sh-smd/rm < 0); c_dry = one & ~wet_col
    dry = np.where(one, loadmass+np.where(c_dry, smd, 0.), 0.)
    wet = np.where(one, np.where(c_dry, 0., smw), 0.)
    defl = fdry.deflection(dry)+fwet.deflection(wet)
    zz = np.where(thick_part, P['cont_ref_elev_m']+load_thick, own)+sh-defl
    return zz+np.where(wet_col & (own < 0), own*rw/(rm-rw), 0.)


def pressure_law(flex):
    """Pass 123's law: uniform 2,830 crust, 'pressure' densification (the model's)."""
    m = densified_mass(Tc0, smd, cont_type, P)
    anom = Tc0-TREF
    own = P['cont_ref_elev_m']+anom*(rm-rc)/rm-m/rm
    if not flex:
        return own+sh-smd/rm
    thin = np.minimum(anom, 0.); load = anom-thin
    # the model's form: the thinned part local, the thickened part and the densified mass on the plate
    one = cont_type
    wet_col = one & (own+sh-smd/rm < 0); c_dry = one & ~wet_col
    dry = np.where(one, rc*load+np.where(c_dry, smd, 0.)+m, 0.)
    wet = np.where(one, np.where(c_dry, 0., smw), 0.)
    defl = fdry.deflection(dry)+fwet.deflection(wet)
    zz = P['cont_ref_elev_m']+load+thin*(rm-rc)/rm+sh-defl
    return zz+np.where(wet_col & (own < 0), own*rw/(rm-rw), 0.)


def layered_law(flex, bb=b, bref=b_ref):
    own = P['cont_ref_elev_m']+(bb-bref)
    if not flex:
        return own+sh-smd/rm
    thick = cont_type & (Tc0 >= TREF)
    return flexed(own, Tc0-TREF, np.where(thick, Mc-M_ref, 0.), thick)


# exact Airy check of the flexed layered law (deflection = load / rho)
class _Airy:
    def __init__(s, rho): s.rho = rho
    def deflection(s, q): return np.asarray(q)/s.rho


_sv = fdry, fwet
fdry, fwet = _Airy(rm), _Airy(rm-rw)
d = layered_law(True)-layered_law(False)
fdry, fwet = _sv
print(f'check, flexed layered law with an exact Airy plate against local: median |difference| '
      f'{np.median(np.abs(d[cont])):.1f} m, p99 {np.percentile(np.abs(d[cont]), 99):.0f} m (the water-load rule)')

lt = -LAMB_K_M_PER_KM*(np.clip(L, None, L_TOP)-LAMB_REF_KM)
LAW = {('pressure', 'flex'): pressure_law(True)+lt, ('pressure', 'local'): pressure_law(False)+lt,
       ('layered', 'flex'): layered_law(True)+lt, ('layered', 'local'): layered_law(False)+lt,
       ('layered, sub-Moho density', 'local'): layered_law(False, b9, b9_ref)+lt}
KEYS = list(LAW)


def wq(v, w, qs):
    o = np.argsort(v); cc = np.cumsum(w[o])/w.sum()
    return np.array([v[o][min(np.searchsorted(cc, x), v.size-1)] for x in qs])


def iqr(v, w):
    q = wq(v, w, (.25, .75)); return float(q[1]-q[0])


# --- beta: CRUST1.0's own buoyant-height slope on its cells, 30-45 km
NC = 64800
wm = a*cont
Acell = np.bincount(cell, weights=wm, minlength=NC)
ok_cell = Acell > 0
Am = np.where(ok_cell, Acell, 1.)
cmean = lambda v: np.bincount(cell, weights=wm*np.nan_to_num(v), minlength=NC)/Am
t1c = cmean(Tc0)/1e3
bc = cmean(b); b9c = cmean(b9); Mcc = cmean(Mc)
sel = ok_cell & (t1c >= 30) & (t1c < 45)
w = Acell[sel]


def wslope(y, x, w):
    xm = (w*x).sum()/w.sum(); ym = (w*y).sum()/w.sum()
    return float((w*(x-xm)*(y-ym)).sum()/(w*(x-xm)**2).sum())


beta = wslope(bc[sel], t1c[sel], w); beta9 = wslope(b9c[sel], t1c[sel], w)
print(f'\nbeta: CRUST1.0 buoyant-height slope on its 30-45 km mask cells ({sel.sum()}): {beta:.1f} m/km against 3,300 '
      f'-> marginal density {rm*(1-beta/1e3):.0f} kg/m3 (the model: {1e3*(rm-rc)/rm:.1f} m/km, 2,830); against CRUST1.0\'s '
      f'own sub-Moho density {beta9:.1f} m/km')
print('  by 3 km bin: mean crystalline column density, kg/m3 | lower-crust share of the column')
for lo in range(30, 45, 3):
    m = ok_cell & (t1c >= lo) & (t1c < lo+3)
    lcs = np.bincount(cell, weights=wm*np.nan_to_num(hl[:, 2][cell]/Tl), minlength=NC)/Am
    print(f'  {lo}-{lo+3} km: {np.average(Mcc[m]/(t1c[m]*1e3), weights=Acell[m]):.0f} | {np.average(lcs[m], weights=Acell[m]):.3f}')

# --- E on nodes
Io = iqr(obs_n[cont], a[cont])
print(f'\nE = IQR(law) - IQR(observed {Io:.0f} m), mask nodes; residual median by crystalline bin 30-35 / 35-40 / 40-45 / 55-80')
for k in KEYS:
    res = obs_n-LAW[k]
    meds = [wq(res[cont & (Tc0 >= lo*1e3) & (Tc0 < hi*1e3)], a[cont & (Tc0 >= lo*1e3) & (Tc0 < hi*1e3)], (.5,))[0]
            for lo, hi in ((30, 35), (35, 40), (40, 45), (55, 80))]
    lo_, hi_ = cont & (Tc0 >= 30e3) & (Tc0 < 45e3), cont & (Tc0 >= 55e3) & (Tc0 < 80e3)
    D = wq(res[hi_], a[hi_], (.5,))[0]-wq(res[lo_], a[lo_], (.5,))[0]
    print(f'  {k[0]:26s} {k[1]:5s} | IQR {iqr(LAW[k][cont], a[cont]):.0f} | E {iqr(LAW[k][cont], a[cont])-Io:+.0f} | '
          + ' / '.join(f'{x:+.0f}' for x in meds) + f' | thick-root D {D:+.0f}')

# --- s: instrumented residual slopes
zc = cmean(z); oc = cmean(obs_n); Scell = cmean(S)
latc = 89.5-np.arange(NC)//360; lonc = -179.5+np.arange(NC) % 360
blk = ((latc+90)//5).astype(int)*72+((lonc+180)//5).astype(int)
MO = np.load(OUTPUTS/'planet-reference'/'moho-independent-n217.npz')
border = [(-125, 49.0), (-95.15, 49.0), (-93.0, 48.6), (-89.6, 48.0), (-86.5, 47.4), (-84.8, 46.6), (-84.1, 46.2),
          (-83.5, 45.9), (-82.4, 45.3), (-82.4, 43.0), (-83.1, 42.3), (-82.7, 41.7), (-81.0, 42.2), (-79.0, 42.9),
          (-79.0, 43.4), (-76.5, 43.6), (-76.0, 44.2), (-74.7, 45.0), (-71.5, 45.0), (-71.0, 45.3), (-70.0, 46.4),
          (-69.2, 47.45), (-68.3, 47.35), (-67.8, 47.0), (-67.8, 45.7), (-67.4, 45.3), (-66.9, 44.8), (-60, 40),
          (-66, 20), (-125, 20)]
lower48 = Poly(border).contains_points(np.c_[lon, lat])


def indep_cells(key, region=None, point=False):
    v = MO[key].astype(float).copy()
    if region is not None:
        v[~region] = np.nan
    cov = cont & np.isfinite(v)
    Ac = np.bincount(cell, weights=a*cov, minlength=NC)
    Hc = np.bincount(cell, weights=a*cov*np.nan_to_num(v), minlength=NC)/np.maximum(Ac, 1e-300)
    use = ok_cell & ((Ac > 0) if point else (Ac >= .5*Acell))
    return Hc*1e3-Scell, use


def iv_mat(Y, x1, xi, w):
    W = w.sum(-1, keepdims=True)
    xim = (w*xi).sum(-1, keepdims=True)/W; x1m = (w*x1).sum(-1, keepdims=True)/W
    den = (w*(x1-x1m)*(xi-xim)).sum(-1)
    ym = (w @ Y)/W
    num = (w*(xi-xim)) @ Y-ym*((w*(xi-xim)).sum(-1, keepdims=True))
    return num/den[..., None]


LAWC = {k: cmean(LAW[k]) for k in KEYS}
print('\ns: instrumented slope of the residual against crystalline thickness, m/km, cells with the independent thickness '
      '30-45 km, all elevations; [90%] over 1,000 draws of 5 degree blocks; change against the pressure law of the same '
      'compensation, paired')
for name, key, reg, pt in (('lower 48 (USGS composite)', 'usgs_na', lower48, False),
                           ('AusMoho points, weighted', 'ausmoho_pts_w', None, True),
                           ('USGS Australia grid', 'usgs_au', None, False), ('Grad Europe', 'grad_eu', None, False)):
    Tci, use = indep_cells(key, reg, pt)
    ti = Tci/1e3
    sel = use & (ti >= 30) & (ti < 45)
    idx = np.flatnonzero(sel); w = Acell[idx]; x1, xi = t1c[idx], ti[idx]
    Y = np.stack([oc[idx]-LAWC[k][idx] for k in KEYS], 1)
    s = iv_mat(Y, x1, xi, w[None])[0]
    bl = blk[idx]; ub, inv = np.unique(bl, return_inverse=True)
    picks = rng.integers(0, ub.size, (NB, ub.size))
    cnt = np.zeros((NB, ub.size)); np.add.at(cnt, (np.repeat(np.arange(NB), ub.size), picks.ravel()), 1)
    sb = iv_mat(Y, x1, xi, cnt[:, inv]*w[None])
    print(f'\n{name}: {sel.sum()} cells')
    for j, k in enumerate(KEYS):
        lo, hi = np.percentile(sb[:, j], (5, 95))
        line = f'  {k[0]:26s} {k[1]:5s} | s {s[j]:+.0f} [{lo:+.0f} .. {hi:+.0f}]'
        if k[0] != 'pressure':
            j0 = KEYS.index(('pressure', k[1]))
            dlo, dhi = np.percentile(sb[:, j]-sb[:, j0], (5, 95))
            frac = (s[j]-s[j0])/abs(s[j0]) if s[j0] < 0 else np.nan
            line += f' | change {s[j]-s[j0]:+.0f} [{dlo:+.0f} .. {dhi:+.0f}], {frac:+.2f} of |s|'
        print(line)
