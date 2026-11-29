"""Pass 122 (journal 174): Astra's test 1 on ordinary crust. Does sorting on CRUST1.0's thickness error make the column
law look too steep (p5c's -55 m/km residual trend from 30 to 45 km), and does an independent Moho narrow the law's
spread? Static; p5c's mask, law, field and lithosphere, on CRUST1.0's 1 degree cells. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p122-moho\\test1_ordinary.py

Needs outputs/planet-reference/moho-independent-n217.npz (moho_on_grid.py)."""
import sys
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Poly

from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import DATA, OUTPUTS
from planet_earth.reference import ice_mask
from planet_tectonics import mantle_flow as mf
from planet_tectonics.params import PARAMS as P
from planet_tectonics.isostasy import sediment_column, _solid_thickness
from planet_tectonics.lithosphere import _hoggard_on, LAMB_REF_KM, LAMB_K_M_PER_KM, OCEANIC_TYPES
from planet_tectonics.deep_crust import densified_mass
sys.path.insert(0, str(Path('outputs/planet-calibration/precheck-p101-degree').resolve()))
from earth_degree_corr import vd2020_alm, LMAX

L_TOP = 177.74
rng = np.random.default_rng(122)
g = CubeSphere(217); a = g.area
rm, rc = P['rho_mantle'], P['rho_crust']
lat = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
r = np.clip((89.5-lat+.5).astype(int), 0, 179); c = np.clip((lon+180).astype(int), 0, 359)
cell = r*360+c
T = np.loadtxt(DATA/'crust1'/'crsthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3     # total (sediment included)
S = np.loadtxt(DATA/'crust1'/'sedthk.xyz')[:, 2].reshape(180, 360)[r, c]*1e3
tn = np.array([l.split() for l in (DATA/'crust1'/'CNtype1-1.txt').read_text().splitlines() if l.strip()])[r, c]
L = _hoggard_on(g, lat, lon, DATA)
z = np.load(OUTPUTS/'planet-reference'/'earth-n217.npz')['elevation_m'].astype(float)
dyn = mf.synthesis(vd2020_alm(False, True), LMAX, g.xyz)*2300./3300.
cont = ~np.isin(tn, OCEANIC_TYPES) & (T >= 20e3) & ~ice_mask(g) & np.isfinite(L) & (z > 0)
M = np.load(OUTPUTS/'planet-reference'/'moho-independent-n217.npz')


def law(Tc, Sd, Lv):
    """Today's PARAMS column on (crystalline m, sediment m, L km), as p5c (clipped L)."""
    one = np.ones(Tc.size, bool)
    solid = _solid_thickness(Sd, P['phi0_continent'], P['compaction_c_continent_per_km'])
    sh, smd, _ = sediment_column(solid, one, P)
    base = (P['cont_ref_elev_m']+(Tc-P['cont_ref_thick_m'])*(rm-rc)/rm-densified_mass(Tc, smd, one, P)/rm
            + sh-smd/rm)
    return base-LAMB_K_M_PER_KM*(np.clip(Lv, None, L_TOP)-LAMB_REF_KM)


def wq(v, w, qs):
    o = np.argsort(v); cc = np.cumsum(w[o])/w.sum()
    return np.array([v[o][min(np.searchsorted(cc, x), v.size-1)] for x in qs])


def iqr(v, w):
    q = wq(v, w, (.25, .75)); return float(q[1]-q[0])


def slope(y, x, w):
    xm = (w*x).sum()/w.sum(); ym = (w*y).sum()/w.sum()
    return float((w*(x-xm)*(y-ym)).sum()/(w*(x-xm)**2).sum())


# --- the p5c check on nodes (IQR of the law 985 m, observed 655 m) ---
pc_node = law(T-S, S, L)
print('p5c check on nodes: IQR law %.0f, observed %.0f (p5c: 985 / 655)' %
      (iqr(pc_node[cont], a[cont]), iqr((z-dyn)[cont], a[cont])))

# --- CRUST1.0 cells: means of the mask nodes ---
NC = 64800
wm = a*cont
Acell = np.bincount(cell, weights=wm, minlength=NC)
ok_cell = Acell > 0
Am = np.where(ok_cell, Acell, 1.)
mean = lambda v: np.bincount(cell, weights=wm*np.nan_to_num(v), minlength=NC)/Am
zc, dc, Lc = mean(z), mean(dyn), mean(L)
Tcell, Scell = mean(T), mean(S)            # constant within a cell
latc = 89.5-np.arange(NC)//360; lonc = -179.5+np.arange(NC) % 360
blk = ((latc+90)//5).astype(int)*72+((lonc+180)//5).astype(int)
obs = zc-dc
law_c1 = law(Tcell-Scell, Scell, Lc)

border = [(-125, 49.0), (-95.15, 49.0), (-93.0, 48.6), (-89.6, 48.0), (-86.5, 47.4), (-84.8, 46.6), (-84.1, 46.2),
          (-83.5, 45.9), (-82.4, 45.3), (-82.4, 43.0), (-83.1, 42.3), (-82.7, 41.7), (-81.0, 42.2), (-79.0, 42.9),
          (-79.0, 43.4), (-76.5, 43.6), (-76.0, 44.2), (-74.7, 45.0), (-71.5, 45.0), (-71.0, 45.3), (-70.0, 46.4),
          (-69.2, 47.45), (-68.3, 47.35), (-67.8, 47.0), (-67.8, 45.7), (-67.4, 45.3), (-66.9, 44.8), (-60, 40),
          (-66, 20), (-125, 20)]
lower48 = Poly(border).contains_points(np.c_[lon, lat])


def indep_cells(key, region=None, point=False, sea=False, unc=None):
    """Independent Moho on the cells: mean over covered mask nodes; coverage rule as journal 174."""
    v = M[key].astype(float).copy()
    if region is not None:
        v[~region] = np.nan
    if unc is not None:
        v[~(M[unc] <= 3.)] = np.nan
    cov = cont & np.isfinite(v)
    Ac = np.bincount(cell, weights=a*cov, minlength=NC)
    Hc = np.bincount(cell, weights=a*cov*np.nan_to_num(v), minlength=NC)/np.maximum(Ac, 1e-300)
    use = ok_cell & ((Ac > 0) if point else (Ac >= .5*Acell))
    Tci = Hc*1e3+(zc if sea else 0.)-Scell
    return Tci, use


def stats(Tci, use, sel):
    """b1, b2, b3, observed slopes, IQRs, residual sd, G on the cells sel (subset of use)."""
    w = Acell[sel]; t1 = (Tcell-Scell)[sel]/1e3; ti = Tci[sel]/1e3
    o, l1 = obs[sel], law_c1[sel]
    li = law(Tci[sel], Scell[sel], Lc[sel])
    r1, ri = o-l1, o-li
    m1 = (t1 >= 30) & (t1 < 45); mi = (ti >= 30) & (ti < 45)
    out = {}
    out['n'] = int(sel.sum()); out['n1'] = int(m1.sum()); out['ni'] = int(mi.sum())
    out['b1'] = slope(r1[m1], t1[m1], w[m1]) if m1.sum() > 5 else np.nan
    out['b2'] = slope(r1[mi], ti[mi], w[mi]) if mi.sum() > 5 else np.nan
    out['b3'] = slope(ri[mi], ti[mi], w[mi]) if mi.sum() > 5 else np.nan
    out['R'] = out['b2']/out['b1']
    out['so1'] = slope(o[m1], t1[m1], w[m1]) if m1.sum() > 5 else np.nan
    out['soi'] = slope(o[mi], ti[mi], w[mi]) if mi.sum() > 5 else np.nan
    out['I1'], out['Ii'], out['Io'] = iqr(l1, w), iqr(li, w), iqr(o, w)
    out['G'] = (out['I1']-out['Ii'])/(out['I1']-out['Io']) if out['I1'] > out['Io'] else np.nan
    sd = lambda v: float(np.sqrt((w*(v-(w*v).sum()/w.sum())**2).sum()/w.sum()))
    out['sd1'], out['sdi'] = sd(r1), sd(ri)
    out['m1'], out['mi'] = float((w*r1).sum()/w.sum()), float((w*ri).sum()/w.sum())
    out['T1iqr'], out['Tiiqr'] = iqr(t1, w), iqr(ti, w)
    out['dT'] = float((w*(ti-t1)).sum()/w.sum())
    out['r'] = float(np.corrcoef(t1, ti)[0, 1])
    # post hoc (journal 174 section 3): b2 is also attenuated by the independent estimate's own noise, by
    # lam = cov(t1, ti) / var(ti) when the two estimates' errors are independent; Rc = R / lam
    t1m, tim = (w*t1).sum()/w.sum(), (w*ti).sum()/w.sum()
    out['lam'] = float((w*(t1-t1m)*(ti-tim)).sum()/(w*(ti-tim)**2).sum())
    out['Rc'] = out['R']/out['lam']
    return out


def boot(Tci, sel, keys=('R', 'G', 'Rc'), nb=1000):
    idx = np.flatnonzero(sel); bl = blk[idx]; ub = np.unique(bl)
    members = {b: idx[bl == b] for b in ub}
    res = {k: [] for k in keys}
    for _ in range(nb):
        pick = rng.choice(ub, ub.size)
        ii = np.concatenate([members[b] for b in pick])
        s = np.zeros(NC, int); np.add.at(s, ii, 1)
        # resampled cells enter with their multiplicity as a weight
        sel2 = s > 0
        save = Acell.copy()
        Acell[:] = save*s
        try:
            st = stats(Tci, sel2, sel2)
        finally:
            Acell[:] = save
        for k in keys:
            res[k].append(st[k])
    return {k: np.nanpercentile(np.array(v), (5, 95)) for k, v in res.items()}


SOURCES = [
    ('lower 48 (USGS composite: Shen & Ritzwoller)', 'usgs_na', lower48, False, False, None, True),
    ('AusMoho measured points, weighted', 'ausmoho_pts_w', None, True, False, None, True),
    ('  same, depth read below sea level', 'ausmoho_pts_w', None, True, True, None, False),
    ('Alaska and Canada (USGS composite)', 'usgs_na', ~lower48, False, False, None, False),
    ('USGS Australia grid (AusMoho interpolated)', 'usgs_au', None, False, False, None, False),
    ('Grad Europe, all', 'grad_eu', None, False, False, None, False),
    ('Grad Europe, own uncertainty <= 3 km', 'grad_eu', None, False, False, 'grad_eu_unc', False),
    ('Szwillus (global; depth below sea level)', 'szwillus', None, False, True, None, False),
    ('South America points, weighted', 'sam_pts_w', None, True, False, None, False),
    ('China stations', 'china_pts', None, True, False, None, False),
]

print('\nresidual = (ETOPO - field) - law; slopes in m per km of crystalline crust, fitted on 30-45 km cells by the')
print('binning estimate. b1: residual of the law on CRUST1.0 against CRUST1.0; b2: same residual against the independent')
print('thickness; R = b2/b1; b3: residual of the law on the independent thickness against it. obs slope: observed height')
print('on CRUST1.0 / on the independent thickness. IQRs in m: law on CRUST1.0 / law on independent / observed; G as journal 174.')
print('90% intervals: bootstrap over 5 degree blocks, 1,000 draws (deciding rows only).')
for name, key, reg, pt, sea, unc, deciding in SOURCES:
    Tci, use = indep_cells(key, reg, pt, sea, unc)
    for lab, sel in (('low (< 500 m)', use & (zc < 500)), ('all elevations', use)):
        if sel.sum() < 10:
            print(f'\n{name} | {lab}: {sel.sum()} cells, not read'); continue
        s = stats(Tci, sel, sel)
        print(f'\n{name} | {lab}: {s["n"]} cells (30-45 km: {s["n1"]} by CRUST1.0, {s["ni"]} by independent); '
              f'r {s["r"]:.2f}; independent - CRUST1.0 crystalline {s["dT"]:+.1f} km')
        line = (f'  b1 {s["b1"]:+.0f}  b2 {s["b2"]:+.0f}  R {s["R"]:.2f}  b3 {s["b3"]:+.0f} | obs slope '
                f'{s["so1"]:+.0f} / {s["soi"]:+.0f}')
        line2 = (f'  IQR {s["I1"]:.0f} / {s["Ii"]:.0f} / {s["Io"]:.0f}  G {s["G"]:+.2f} | residual mean '
                 f'{s["m1"]:+.0f} / {s["mi"]:+.0f}, sd {s["sd1"]:.0f} / {s["sdi"]:.0f} | crystalline IQR '
                 f'{s["T1iqr"]:.1f} / {s["Tiiqr"]:.1f} km')
        if deciding:
            b = boot(Tci, sel)
            line += f'  [R 90%: {b["R"][0]:.2f} .. {b["R"][1]:.2f}]'
            line2 += f'  [G 90%: {b["G"][0]:+.2f} .. {b["G"][1]:+.2f}]'
            line2 += (f'\n  post hoc, not deciding: lam {s["lam"]:.2f}, R / lam {s["Rc"]:.2f} '
                      f'[90%: {b["Rc"][0]:.2f} .. {b["Rc"][1]:.2f}]')
        else:
            line2 += f'\n  post hoc, not deciding: lam {s["lam"]:.2f}, R / lam {s["Rc"]:.2f}'
        print(line); print(line2)
        if deciding and lab.startswith('low'):
            for lo, hi in ((30, 35), (35, 40), (40, 45)):
                t1 = (Tcell-Scell)/1e3; ti = Tci/1e3; w = Acell
                r1 = obs-law_c1
                m1 = sel & (t1 >= lo) & (t1 < hi); mi = sel & (ti >= lo) & (ti < hi)
                f = lambda m: wq(r1[m], w[m], (.5,))[0] if m.sum() else np.nan
                print(f'    {lo}-{hi} km: residual of the law on CRUST1.0, median, binned by CRUST1.0 {f(m1):+.0f} '
                      f'({m1.sum()} cells) / by independent {f(mi):+.0f} ({mi.sum()} cells)')
