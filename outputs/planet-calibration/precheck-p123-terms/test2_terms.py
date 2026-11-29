"""Pass 123 (journal 175): Astra's test 2. Which column term makes the law on Earth's columns too steep on ordinary
crust, too wide, and too low on the thick roots? 32 laws: compensation (the model's Te 30 km flexure, or p5c's local
Airy) x densification ('pressure', 'uniform') x L (capped at 177.74 km, uncapped) x lithosphere product (SL2013sv,
CAM2016, 3D2015-07Sv, SLNAAFSA). Static. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p123-terms\\test2_terms.py

Needs outputs/planet-reference/moho-independent-n217.npz (precheck-p122-moho/moho_on_grid.py)."""
import itertools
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
from planet_tectonics.lithosphere import LAMB_REF_KM, LAMB_K_M_PER_KM, OCEANIC_TYPES
from planet_tectonics.deep_crust import densified_mass
sys.path.insert(0, str(Path('outputs/planet-calibration/precheck-p101-degree').resolve()))
from earth_degree_corr import vd2020_alm, LMAX

L_TOP = 177.74
NB = 1000
rng = np.random.default_rng(123)
g = CubeSphere(217); a = g.area
rm, rc, rw = P['rho_mantle'], P['rho_crust'], P['rho_water']
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
cell = r*360+c
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3     # total (sediment included)
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
LITH = Path('Hoggard2020', 'twksd-osfstorage-archive', 'supplementary_datasets', 'lithospheric_thickness_maps', 'global')
PRODUCTS = ('SL2013sv', 'CAM2016', '3D2015-07Sv', 'SLNAAFSA')


def product_on(name):
    """A Hoggard 2020 LAB map (km) at the nodes, nearest 0.5 degree cell (as lithosphere._hoggard_on)."""
    d = np.loadtxt(DATA/LITH/name/f'{name}.csv', delimiter=',')
    grid = np.full((361, 721), np.nan)
    grid[np.round((90-d[:, 1])*2).astype(int), np.round((d[:, 0] % 360)*2).astype(int) % 720] = d[:, 2]
    grid[:, 720] = grid[:, 0]
    return grid[np.round((90-lat)*2).astype(int), np.round((lon % 360)*2).astype(int)]


LP = {k: product_on(k) for k in PRODUCTS}
z = np.load(OUTPUTS/'planet-reference'/'earth-n217.npz')['elevation_m'].astype(float)
dyn = mf.synthesis(vd2020_alm(False, True), LMAX, g.xyz)*2300./3300.
cont_type = ~np.isin(tn, OCEANIC_TYPES)
p5c = cont_type & (T >= 20e3) & ~ice_mask(g) & np.isfinite(LP['SL2013sv']) & (z > 0)
cont = p5c.copy()
for k in PRODUCTS:
    cont &= np.isfinite(LP[k])
print(f'mask: p5c {p5c.sum()} nodes; with all four products defined {cont.sum()} ({a[cont].sum()/a[p5c].sum():.4f} of the area)')
obs_n = z-dyn
Tc0 = T-S
solid = _solid_thickness(S, P['phi0_continent'], P['compaction_c_continent_per_km'])
sh, smd, smw = sediment_column(solid, np.ones(g.size, bool), P)
TE = P['te_m']
fdry = SphereFlexure.for_graph(g, TE, rho_load=1., rho_mantle=rm)
fwet = SphereFlexure.for_graph(g, TE, rho_load=1., rho_mantle=rm-rw)
print(f'flexure: Te {TE/1e3:.0f} km, flexural parameter {fdry.alpha_m/1e3:.0f} km, lmax {fdry.lmax}')


def crust_part(Tc, dens, flex, sed=True):
    """The law without its lithosphere term on every node (m): the model's continental column (surface.elevation,
    water_load_rule 'column', thinning_local_isostasy, continental_sediment, sea at 0) with oceanic loads left at zero
    (flex), or p5c's local Airy column (not flex)."""
    one = cont_type
    h, md, mw = (sh, smd, smw) if sed else (0.*sh, 0.*smd, 0.*smw)
    m = densified_mass(Tc, md, one, {**P, 'crust_density_rule': dens})
    anom = Tc-P['cont_ref_thick_m']
    own = P['cont_ref_elev_m']+anom*(rm-rc)/rm-m/rm
    if not flex:
        return own+h-md/rm
    thin = np.minimum(anom, 0.); load = anom-thin
    wet_col = one & (own+h-md/rm < 0); c_dry = one & ~wet_col
    dry = np.where(one, rc*load+np.where(c_dry, md, 0.)+m, 0.)
    wet = np.where(one, np.where(c_dry, 0., mw), 0.)
    defl = fdry.deflection(dry)+fwet.deflection(wet)
    zz = P['cont_ref_elev_m']+load+thin*(rm-rc)/rm+h-defl
    return zz+np.where(wet_col & (own < 0), own*rw/(rm-rw), 0.)


def l_term(prod, cap):
    L = LP[prod]
    return -LAMB_K_M_PER_KM*((np.clip(L, None, L_TOP) if cap else L)-LAMB_REF_KM)


# sanity checks of the flexed column. (1) An exact Airy "plate" (deflection = load / rho) gives back the local column on
# dry land: the algebra. (2) Te 2 km at the same lmax: what the transform does to CRUST1.0's 1 degree tile edges.
class _Airy:
    def __init__(s, rho): s.rho = rho
    def deflection(s, q): return np.asarray(q)/s.rho


_save = fdry, fwet
for name_, pair in (('exact Airy', (_Airy(rm), _Airy(rm-rw))),
                    ('Te 2 km, lmax 480', (SphereFlexure.for_graph(g, 2e3, rho_load=1., rho_mantle=rm, lmax=fdry.lmax),
                                           SphereFlexure.for_graph(g, 2e3, rho_load=1., rho_mantle=rm-rw, lmax=fdry.lmax)))):
    fdry, fwet = pair
    d_chk = crust_part(Tc0, 'pressure', True)-crust_part(Tc0, 'pressure', False)
    print(f'check, {name_} against local on the mask: median |difference| {np.median(np.abs(d_chk[cont])):.1f} m, '
          f'p99 {np.percentile(np.abs(d_chk[cont]), 99):.0f} m')
fdry, fwet = _save

CONFIGS = list(itertools.product(('flex', 'local'), ('pressure', 'uniform'), ('cap', 'uncap'), PRODUCTS))
DEFAULT = ('flex', 'pressure', 'cap', 'SL2013sv')
lab = lambda k: f'{k[0]:5s} {k[1]:8s} {k[2]:5s} {k[3]}'


def laws(Tc):
    """Every law's node elevation for one crystalline field."""
    cp = {(f, d): crust_part(Tc, d, f == 'flex') for f in ('flex', 'local') for d in ('pressure', 'uniform')}
    lt = {(p, cp_): l_term(p, cp_ == 'cap') for p in PRODUCTS for cp_ in ('cap', 'uncap')}
    return {k: cp[(k[0], k[1])]+lt[(k[3], k[2])] for k in CONFIGS}, cp


LAW, CP = laws(Tc0)


def wq(v, w, qs):
    o = np.argsort(v); cc = np.cumsum(w[o])/w.sum()
    return np.array([v[o][min(np.searchsorted(cc, x), v.size-1)] for x in qs])


def iqr(v, w):
    q = wq(v, w, (.25, .75)); return float(q[1]-q[0])


# ---------------- reproduction and spread (nodes, global mask) ----------------
loc_def = ('local', 'pressure', 'cap', 'SL2013sv')
print(f'\np5c check on nodes (p5c mask): IQR law {iqr(LAW[loc_def][p5c], a[p5c]):.0f}, observed '
      f'{iqr(obs_n[p5c], a[p5c]):.0f} (p5c: 985 / 655)')
Io = iqr(obs_n[cont], a[cont])
print(f'\nQ3, the spread on the mask nodes: observed IQR {Io:.0f} m. E = IQR(law) - IQR(observed).')
E = {}
for k in CONFIGS:
    E[k] = iqr(LAW[k][cont], a[cont])-Io
print('law (compensation, densification, L, product) | IQR | E | residual median by crystalline km: '
      '20-30 / 30-35 / 35-40 / 40-45 / 45-55 / 55-80')
for k in CONFIGS:
    res = obs_n-LAW[k]
    meds = []
    for lo, hi in ((20, 30), (30, 35), (35, 40), (40, 45), (45, 55), (55, 80)):
        m = cont & (Tc0 >= lo*1e3) & (Tc0 < hi*1e3)
        meds.append(wq(res[m], a[m], (.5,))[0])
    tag = ' <- default' if k == DEFAULT else (' <- p5c' if k == loc_def else '')
    print(f'{lab(k)} | {E[k]+Io:.0f} | {E[k]:+.0f} | ' + ' / '.join(f'{x:+.0f}' for x in meds) + tag)

# ---------------- distance from water (reported) ----------------
dl = gl.distance_to(z <= 0, g.nbr, g.dist, 3000e3)
print('\nresidual mean by distance from water (km): 0-150 / 150-400 / 400-800 / 800+')
for k in [c_ for c_ in CONFIGS if c_[3] == 'SL2013sv']+[('flex', 'pressure', 'cap', p) for p in PRODUCTS[1:]]:
    res = obs_n-LAW[k]
    vals = []
    for lo, hi in ((0, 150e3), (150e3, 400e3), (400e3, 800e3), (800e3, 9e9)):
        m = cont & (dl >= lo) & (dl < hi)
        vals.append((res[m]*a[m]).sum()/a[m].sum())
    print(f'{lab(k)} | ' + ' / '.join(f'{x:+.0f}' for x in vals))

# ---------------- 1 degree cells ----------------
NC = 64800
wm = a*cont
Acell = np.bincount(cell, weights=wm, minlength=NC)
ok_cell = Acell > 0
Am = np.where(ok_cell, Acell, 1.)
cmean = lambda v: np.bincount(cell, weights=wm*np.nan_to_num(v), minlength=NC)/Am
zc, oc = cmean(z), cmean(obs_n)
Tcell, Scell = cmean(T), cmean(S)
latc = 89.5-np.arange(NC)//360; lonc = -179.5+np.arange(NC) % 360
blk = ((latc+90)//5).astype(int)*72+((lonc+180)//5).astype(int)
M = np.load(OUTPUTS/'planet-reference'/'moho-independent-n217.npz')
border = [(-125, 49.0), (-95.15, 49.0), (-93.0, 48.6), (-89.6, 48.0), (-86.5, 47.4), (-84.8, 46.6), (-84.1, 46.2),
          (-83.5, 45.9), (-82.4, 45.3), (-82.4, 43.0), (-83.1, 42.3), (-82.7, 41.7), (-81.0, 42.2), (-79.0, 42.9),
          (-79.0, 43.4), (-76.5, 43.6), (-76.0, 44.2), (-74.7, 45.0), (-71.5, 45.0), (-71.0, 45.3), (-70.0, 46.4),
          (-69.2, 47.45), (-68.3, 47.35), (-67.8, 47.0), (-67.8, 45.7), (-67.4, 45.3), (-66.9, 44.8), (-60, 40),
          (-66, 20), (-125, 20)]
lower48 = Poly(border).contains_points(np.c_[lon, lat])


def indep_cells(key, region=None, point=False, sea=False):
    v = M[key].astype(float).copy()
    if region is not None:
        v[~region] = np.nan
    cov = cont & np.isfinite(v)
    Ac = np.bincount(cell, weights=a*cov, minlength=NC)
    Hc = np.bincount(cell, weights=a*cov*np.nan_to_num(v), minlength=NC)/np.maximum(Ac, 1e-300)
    use = ok_cell & ((Ac > 0) if point else (Ac >= .5*Acell))
    return Hc*1e3+(zc if sea else 0.)-Scell, use


LAWC = {k: cmean(LAW[k]) for k in CONFIGS}
t1c = (Tcell-Scell)/1e3
# term split for the default and p5c's law: crust (with densification), sediment, L
TERM = {}
for f in ('flex', 'local'):
    full = CP[(f, 'pressure')]; nos = crust_part(Tc0, 'pressure', f == 'flex', sed=False)
    TERM[f] = {'crust': cmean(nos), 'sediment': cmean(full-nos), 'L': cmean(l_term('SL2013sv', True))}


def iv(y, x1, xi, w):
    """Instrumented slope cov(y, xi) / cov(x1, xi), weighted."""
    W = w.sum(); xm = (w*xi).sum()/W
    return float((w*(y-(w*y).sum()/W)*(xi-xm)).sum()/(w*(x1-(w*x1).sum()/W)*(xi-xm)).sum())


def iv_mat(Y, x1, xi, w):
    """Instrumented slopes of every column of Y (cells x laws) at once; w may be (draws x cells)."""
    W = w.sum(-1, keepdims=True)
    xim = (w*xi).sum(-1, keepdims=True)/W; x1m = (w*x1).sum(-1, keepdims=True)/W
    den = (w*(x1-x1m)*(xi-xim)).sum(-1)
    ym = (w @ Y)/W
    num = (w*(xi-xim)) @ Y-ym*((w*(xi-xim)).sum(-1, keepdims=True))
    return num/den[..., None]


SETS = [('lower 48 (USGS composite)', 'usgs_na', lower48, False, True),
        ('AusMoho points, weighted', 'ausmoho_pts_w', None, True, True),
        ('USGS Australia grid', 'usgs_au', None, False, False),
        ('Grad Europe', 'grad_eu', None, False, False),
        ('South America points, weighted', 'sam_pts_w', None, True, False),
        ('China stations', 'china_pts', None, True, False),
        ('Alaska and Canada', 'usgs_na', ~lower48, False, False),
        ('Szwillus (global; below sea level)', 'szwillus', None, False, False)]
print('\nQ1/Q2, ordinary crust: s = instrumented slope of the residual (observed - law) against crystalline thickness, '
      'm/km,\non 1 degree cells whose independent thickness is 30-45 km. 90% intervals: 1,000 draws of 5 degree blocks; '
      'change = law - default, paired.')
S_ALL = {}
for name, key, reg, pt, deciding in SETS:
    sea = key == 'szwillus'
    Tci, use = indep_cells(key, reg, pt, sea)
    ti = Tci/1e3
    for elab, sel0 in (('all elevations', use), ('low (< 500 m)', use & (zc < 500))):
        sel = sel0 & (ti >= 30) & (ti < 45)
        if sel.sum() < 20:
            print(f'\n{name} | {elab}: {sel.sum()} cells, not read'); continue
        idx = np.flatnonzero(sel); w = Acell[idx]
        x1, xi = t1c[idx], ti[idx]
        Y = np.stack([oc[idx]-LAWC[k][idx] for k in CONFIGS], 1)
        s = iv_mat(Y, x1, xi, w[None])[0]
        W = w.sum(); xim = (w*xi).sum()/W
        lam = float((w*(x1-(w*x1).sum()/W)*(xi-xim)).sum()/(w*(xi-xim)**2).sum())
        print(f'\n{name} | {elab}: {sel.sum()} cells; lambda {lam:.2f}; r {np.corrcoef(x1, xi)[0, 1]:.2f}')
        so = iv(oc[idx], x1, xi, w)
        for f in ('flex', 'local'):
            tt = {k_: iv(v[idx], x1, xi, w) for k_, v in TERM[f].items()}
            print(f'  term slopes ({f}, pressure, capped, SL2013sv): observed {so:+.0f}; crust {tt["crust"]:+.0f}, '
                  f'sediment {tt["sediment"]:+.0f}, L {tt["L"]:+.0f}; residual {so-sum(tt.values()):+.0f}')
        if deciding:
            bl = blk[idx]; ub, inv = np.unique(bl, return_inverse=True)
            picks = rng.integers(0, ub.size, (NB, ub.size))
            cnt = np.zeros((NB, ub.size)); np.add.at(cnt, (np.repeat(np.arange(NB), ub.size), picks.ravel()), 1)
            wb = cnt[:, inv]*w[None]
            sb = iv_mat(Y, x1, xi, wb)
        d0 = CONFIGS.index(DEFAULT)
        S_ALL[(name, elab)] = dict(zip(CONFIGS, s))
        for j, k in enumerate(CONFIGS):
            line = f'  {lab(k)} | s {s[j]:+.0f}'
            if deciding:
                lo, hi = np.nanpercentile(sb[:, j], (5, 95))
                line += f' [{lo:+.0f} .. {hi:+.0f}]'
                if j != d0:
                    dlo, dhi = np.nanpercentile(sb[:, j]-sb[:, d0], (5, 95))
                    line += f' | change {s[j]-s[d0]:+.0f} [{dlo:+.0f} .. {dhi:+.0f}]'
            print(line + (' <- default' if j == d0 else ''))

# ---------------- Q4, thick roots ----------------
print('\nQ4, thick roots: D = residual median on 55-80 km crystalline less on 30-45 km (m), the law under each densification,'
      '\nother settings as given. By CRUST1.0: nodes, global mask. By the independent sets: the law on the independent '
      'thickness\n(substituted on the nodes of the covered cells), cells binned by it.')


def D_nodes(res, Tc, m0):
    hi = m0 & (Tc >= 55e3) & (Tc < 80e3); lo = m0 & (Tc >= 30e3) & (Tc < 45e3)
    return wq(res[hi], a[hi], (.5,))[0]-wq(res[lo], a[lo], (.5,))[0], int(hi.sum())


for f, cap in (('flex', 'cap'), ('flex', 'uncap'), ('local', 'cap')):
    for prod in PRODUCTS:
        vals = []
        for d in ('pressure', 'uniform'):
            k = (f, d, cap, prod)
            Dv, n = D_nodes(obs_n-LAW[k], Tc0, cont)
            vals.append(Dv)
        print(f'CRUST1.0 | {f} {cap} {prod}: D pressure {vals[0]:+.0f}, uniform {vals[1]:+.0f}, ratio {vals[1]/vals[0]:.2f} '
              f'({n} nodes at 55-80 km)')


def pooled(keys, point, sea=False):
    Tci = np.full(NC, np.nan); use = np.zeros(NC, bool)
    for kk in keys:
        t, u = indep_cells(kk, None, point, sea)
        u = u & ~use
        Tci[u] = t[u]; use |= u
    return Tci, use


for setname, keys, point in (('points (South America + China stations)', ('sam_pts_w', 'china_pts'), True),
                             ('maps (South America + China maps)', ('sam_grid', 'china_grid'), False)):
    for sea in (False, True):
        Tci, use = pooled(keys, point, sea)
        Tn = Tc0.copy(); cn = use[cell] & cont_type
        Tn[cn] = Tci[cell][cn]
        LS, _ = laws(Tn)
        ti = Tci/1e3
        hi = use & (ti >= 55) & (ti < 80); lo = use & (ti >= 30) & (ti < 45)
        print(f'\n{setname}{" (read below sea level)" if sea else ""}: {hi.sum()} cells at 55-80 km, {lo.sum()} at 30-45 km')
        for f, cap in (('flex', 'cap'), ('flex', 'uncap'), ('local', 'cap')):
            for prod in PRODUCTS if (f, cap) == ('flex', 'cap') else ('SL2013sv',):
                vals = []
                for d in ('pressure', 'uniform'):
                    res = oc-cmean(LS[(f, d, cap, prod)])
                    vals.append(wq(res[hi], Acell[hi], (.5,))[0]-wq(res[lo], Acell[lo], (.5,))[0])
                print(f'  {f} {cap} {prod}: D pressure {vals[0]:+.0f}, uniform {vals[1]:+.0f}, '
                      f'ratio {vals[1]/vals[0]:.2f}')
        # reported: the law on CRUST1.0, same cells
        res = oc-LAWC[DEFAULT]
        print(f'  reported: default law on CRUST1.0, cells binned by the independent thickness: D '
              f'{wq(res[hi], Acell[hi], (.5,))[0]-wq(res[lo], Acell[lo], (.5,))[0]:+.0f}; mean independent - CRUST1.0 '
              f'on the 55-80 km cells {np.average(ti[hi]-t1c[hi], weights=Acell[hi]):+.1f} km')

# ---------------- best of 32 (reported) ----------------
print('\nreported, not deciding: the five laws with the smallest |s| summed over the two deciding sets (all elevations)')
k1, k2 = ('lower 48 (USGS composite)', 'all elevations'), ('AusMoho points, weighted', 'all elevations')
best = sorted(CONFIGS, key=lambda k: abs(S_ALL[k1][k])+abs(S_ALL[k2][k]))[:5]
for k in best:
    print(f'  {lab(k)}: s {S_ALL[k1][k]:+.0f} / {S_ALL[k2][k]:+.0f}; E {E[k]:+.0f}')

# ---------------- reported: the spread on continuous independent maps (added after the first reading) ----------------
# Is the flexed law's extra width CRUST1.0's 1 degree tile edges? On a region a continuous map covers, substitute the
# map's crystalline thickness node by node (Moho below the surface less CRUST1.0's sediment; below sea level for
# Szwillus), and read the IQR of the flexed and the local law (pressure, capped, SL2013sv) against the observed, on the
# region's mask nodes. Also on 1 degree cell means of CRUST1.0's law.
print('\nreported, not deciding: IQR (m) on a region a continuous map covers: observed | law on CRUST1.0 flexed / local | '
      'law on the map flexed / local')
for name, key, reg in (('lower 48 (USGS composite)', 'usgs_na', lower48), ('Alaska and Canada', 'usgs_na', ~lower48),
                       ('USGS Australia grid', 'usgs_au', None), ('Grad Europe', 'grad_eu', None),
                       ('South America map', 'sam_grid', None), ('China map', 'china_grid', None),
                       ('Szwillus, all of the mask', 'szwillus', None)):
    v = M[key].astype(float).copy()
    if reg is not None:
        v[~reg] = np.nan
    have = cont_type & np.isfinite(v)
    Tn = Tc0.copy()
    Tn[have] = v[have]*1e3+(z[have] if key == 'szwillus' else 0.)-S[have]
    m = cont & have
    out = []
    for TT in (Tc0, Tn):
        for f in ('flex', 'local'):
            out.append(iqr((crust_part(TT, 'pressure', f == 'flex')+l_term('SL2013sv', True))[m], a[m]))
    print(f'  {name} ({m.sum()} nodes) | {iqr(obs_n[m], a[m]):.0f} | {out[0]:.0f} / {out[1]:.0f} | {out[2]:.0f} / {out[3]:.0f}')
okc = ok_cell & (Acell > .5*np.bincount(cell, weights=a*cont_type, minlength=NC))
print(f'  1 degree cell means, global mask ({okc.sum()} cells) | {iqr(oc[okc], Acell[okc]):.0f} | '
      f'{iqr(LAWC[DEFAULT][okc], Acell[okc]):.0f} / {iqr(LAWC[loc_def][okc], Acell[okc]):.0f} | -')
