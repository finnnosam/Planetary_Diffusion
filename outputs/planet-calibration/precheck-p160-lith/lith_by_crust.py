"""Pass 160 (journal 220): lithosphere thickness L and its elevation term C by crystalline-crust bin, model (saved
thermal age, the run's frame) against Hoggard et al. 2020's four products uncapped, on far land and on the
crust-defined interior. Rule: rule.md (written first).  python lith_by_crust.py <arm dir>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
from pathlib import Path
import numpy as np
import common as C
from planet_grid.paths import DATA
from planet_landscape import graph_landscape as gl
from planet_tectonics import lithosphere as lt

ARM = sys.argv[1]
g = C.graph(); a = g.area
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
p = C.run_params(f'{ARM}/seed1001')
REF, K, TOP = lt.LAMB_REF_KM, lt.LAMB_K_M_PER_KM, lt.LAMB_L_KM[-1]
EDGES = [0, 30, 35, 40, 45, 50, 1e9]; NAMES = ['<30', '30-35', '35-40', '40-45', '45-50', '>=50']
B2 = ((35e3, 40e3), (40e3, 45e3))
PRODUCTS = ('SL2013sv', 'CAM2016', '3D2015-07Sv', 'SLNAAFSA')
LITH = Path('Hoggard2020', 'twksd-osfstorage-archive', 'supplementary_datasets', 'lithospheric_thickness_maps', 'global')


def far_mask(zz, valid):
    land = zz > 0
    d = gl.distance_to(~land & land[nb].any(1), g.nbr, g.dist, 301e3)
    return land & valid & (d >= 300e3)


def interior(cont, src):
    return cont & (gl.distance_to(src, g.nbr, g.dist, 301e3) >= 300e3)


def wm(x, m):
    m = m & np.isfinite(x); W = a[m].sum()
    return float((a[m]*x[m]).sum()/W) if W > 0 else np.nan


def slope(L, T, m):
    m = m & np.isfinite(L) & (T >= 30e3) & (T < 50e3); w = a[m]; x = T[m]/1e3; y = L[m]
    xm, ym = np.average(x, weights=w), np.average(y, weights=w)
    return float((w*(x-xm)*(y-ym)).sum()/(w*(x-xm)**2).sum())


def cterm(L, cap):
    return -K*((np.clip(L, lt.LAMB_L_KM[0], TOP) if cap else L)-REF)


def rows(L, T, m):
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        k = m & (T >= lo*1e3) & (T < hi*1e3) & np.isfinite(L)
        W = a[k].sum()
        out.append((W, wm(L, k), a[k & (L >= TOP-.05)].sum()/W if W else np.nan, a[k & (L < 112)].sum()/W if W else np.nan))
    tot = sum(r[0] for r in out)
    return [(r[0]/tot,)+r[1:] for r in out]


def show(lab, R, sl):
    print(f"  {lab:24} " + ' | '.join(f"{n} {r[0]:.3f} L {r[1]:5.1f} cap+ {r[2]:.2f} <112 {r[3]:.2f}" for n, r in zip(NAMES, R))
          + f" | dL/dT {sl:+.2f} km/km")


E = C.earth(p)
ice, cont, Tc1, ze = E['ice'], E['cont'], E['Tc'], E['z']
lat, lon = E['lat'], E['lon']


def product_on(name):
    d = np.loadtxt(DATA/LITH/name/f'{name}.csv', delimiter=',')
    grid = np.full((361, 721), np.nan)
    grid[np.round((90-d[:, 1])*2).astype(int), np.round((d[:, 0] % 360)*2).astype(int) % 720] = d[:, 2]
    grid[:, 720] = grid[:, 0]
    return grid[np.round((90-lat)*2).astype(int), np.round((lon % 360)*2).astype(int)]


LE = {k: product_on(k) for k in PRODUCTS}
EM = {'far': far_mask(ze, ~ice) & cont, 'int': interior(cont & ~ice, ~cont & ~ice)}

# model
MOD = []
for sd in C.SEEDS:
    P = C.planet(sd, 't+0000.0', ARM)
    zz = P['zd']-P['sea']; c = P['cont']
    L = np.where(c, lt.thickness_km(np.nan_to_num(P['age']), p), np.nan)
    MOD.append(dict(L=L, T=P['T'], age=P['age'], C=np.where(c, P['cterm'], np.nan),
                    far=far_mask(zz, np.ones(g.size, bool)) & c, int=interior(c, ~c)))

for mk in ('far', 'int'):
    print(f"\n=== mask: {mk} ===")
    print('Q1. per crystalline bin: share of the mask, mean L (km), share at / above the cap (177.7 km), share below 112 km')
    Rm = [rows(M['L'], M['T'], M[mk]) for M in MOD]
    Rmm = [tuple(np.nanmean([r[b][i] for r in Rm]) for i in range(4)) for b in range(6)]
    show('model (six-seed mean)', Rmm, np.mean([slope(M['L'], M['T'], M[mk]) for M in MOD]))
    for k in PRODUCTS:
        show(f'Earth {k}', rows(LE[k], Tc1, EM[mk]), slope(LE[k], Tc1, EM[mk]))
    # weights: the model's 35-40 / 40-45 shares
    sh = np.array([np.mean([a[M[mk] & (M['T'] >= lo) & (M['T'] < hi)].sum() for M in MOD]) for lo, hi in B2]); w = sh/sh.sum()
    cm = np.array([np.mean([wm(M['C'], M[mk] & (M['T'] >= lo) & (M['T'] < hi)) for M in MOD]) for lo, hi in B2])
    print(f"Q2. weights {w[0]:.3f} / {w[1]:.3f}; model C {cm[0]:+.0f} / {cm[1]:+.0f} m")
    G = []
    for k in PRODUCTS:
        ec = np.array([wm(cterm(LE[k], False), EM[mk] & (Tc1 >= lo) & (Tc1 < hi)) for lo, hi in B2])
        ek = np.array([wm(cterm(LE[k], True), EM[mk] & (Tc1 >= lo) & (Tc1 < hi)) for lo, hi in B2])
        gc, gk = float((w*(cm-ec)).sum()), float((w*(cm-ek)).sum())
        G.append(gc)
        print(f"   {k:11}: Earth C uncapped {ec[0]:+.0f} / {ec[1]:+.0f}, clipped {ek[0]:+.0f} / {ek[1]:+.0f}; "
              f"G_C {gc:+.0f} = G_cap {gk:+.0f} + cap's part {gc-gk:+.0f}")
    print(f"   G_C median over the four products {np.median(G):+.0f} m (range {min(G):+.0f} ... {max(G):+.0f})")
    q = []
    for M in MOD:
        k = M[mk] & (M['T'] >= 35e3) & (M['T'] < 45e3) & np.isfinite(M['L'])
        q.append((a[k & (M['L'] >= TOP-.05)].sum()/a[k].sum(), a[k & (M['L'] < 112)].sum()/a[k].sum(), wm(M['age'], k)))
    q = np.array(q)
    print(f"Q3. model 35-45 km: share at the cap {q[:, 0].mean():.2f} (per seed {' '.join(f'{x:.2f}' for x in q[:, 0])}), "
          f"below 112 km {q[:, 1].mean():.2f}, mean thermal age {q[:, 2].mean():.0f} Myr")
