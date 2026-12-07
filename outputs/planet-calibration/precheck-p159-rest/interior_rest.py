"""Pass 159 (journal 219): Earth's rest against the model's column law on far land and the crust-defined interior,
35-40 / 40-45 km crystalline bins: CRUST1.0's own binning against Szwillus et al. 2019's, the lithosphere uncapped
and by product, and pass 157's mix / height split with Earth binned on Szwillus. Rule: rule.md (written first).
  python interior_rest.py <arm dir>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
from pathlib import Path
import numpy as np
import common as C
from planet_grid.paths import DATA, OUTPUTS
from planet_landscape import graph_landscape as gl
from planet_tectonics import lithosphere as lt
from planet_tectonics.deep_crust import densified_mass

ARM = sys.argv[1]
g = C.graph(); a = g.area
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
p = C.run_params(f'{ARM}/seed1001')
rc, rm, rw = p['rho_crust'], p['rho_mantle'], p['rho_water']
E = C.earth(p)
z, ice, cont, S = E['z'], E['ice'], E['cont'], E['S']
W = {'far': np.array([.613, .387]), 'int': np.array([.692, .308])}      # the model's bin shares (journals 217, 218)
BINS = ((35e3, 40e3), (40e3, 45e3))
EDGES = [0, 30, 35, 40, 45, 50, 1e9]


def far_mask(zz, valid):
    land = zz > 0
    d = gl.distance_to(~land & land[nb].any(1), g.nbr, g.dist, 301e3)
    return land & valid & (d >= 300e3)


far = far_mask(z, ~ice) & cont
intr = cont & ~ice & (gl.distance_to(~cont & ~ice, g.nbr, g.dist, 301e3) >= 300e3)
M = {'far': far, 'int': intr}

# the law's crust terms for a crystalline thickness (sediment as common.earth books it)
h = S; phi0, cc = p['phi0_continent'], p['compaction_c_continent_per_km']/1e3
sm_dry = p['rho_grain']*(h-phi0/cc*(1-np.exp(-cc*h)))+rw*(h-(h-phi0/cc*(1-np.exp(-cc*h))))


def crust_terms(Tc):
    return p['cont_ref_elev_m']+(Tc-p['cont_ref_thick_m'])*(rm-rc)/rm-densified_mass(Tc, sm_dry, np.ones(Tc.size, bool), p)/rm+E['sedc']


Tc1 = E['Tc']
szw = np.load(OUTPUTS/'planet-reference'/'moho-independent-n217.npz')['szwillus'].astype(float)
TcS = szw*1e3+z-S                                   # Moho below sea level + elevation = crust; minus sediment
print(f"Szwillus against CRUST1.0 crystalline on far land: mean {np.average(TcS[far]-Tc1[far], weights=a[far])/1e3:+.2f} km, "
      f"sd {np.sqrt(np.average((TcS[far]-Tc1[far])**2, weights=a[far]))/1e3:.2f} km, corr "
      f"{np.corrcoef(TcS[far], Tc1[far])[0, 1]:.2f}")

# lithosphere products (Hoggard 2020, as precheck-p123-terms)
LITH = Path('Hoggard2020', 'twksd-osfstorage-archive', 'supplementary_datasets', 'lithospheric_thickness_maps', 'global')
lat, lon = E['lat'], E['lon']


def product_on(name):
    d = np.loadtxt(DATA/LITH/name/f'{name}.csv', delimiter=',')
    grid = np.full((361, 721), np.nan)
    grid[np.round((90-d[:, 1])*2).astype(int), np.round((d[:, 0] % 360)*2).astype(int) % 720] = d[:, 2]
    grid[:, 720] = grid[:, 0]
    return grid[np.round((90-lat)*2).astype(int), np.round((lon % 360)*2).astype(int)]


TOP = lt.LAMB_L_KM[-1]


def cterm(L, cap):
    LL = np.clip(L, lt.LAMB_L_KM[0], TOP) if cap else L
    return np.nan_to_num(-lt.LAMB_K_M_PER_KM*(LL-lt.LAMB_REF_KM))


ct1 = crust_terms(Tc1); ctS = crust_terms(TcS)
C0 = cterm(E['L'], True)
rest = {'CRUST1.0': z-ct1-C0, 'Szwillus': z-ctS-C0}


def wrest(r, Tc, mask, w):
    vals = []
    for lo, hi in BINS:
        m = mask & (Tc >= lo) & (Tc < hi) & np.isfinite(r)
        vals.append(np.average(r[m], weights=a[m]))
    return float((w*np.array(vals)).sum()), vals


print('\nWeighted rest (m) = sum_b w_b mean(rest), bins 35-40 / 40-45 km; per bin in brackets')
R0 = {}
for k in ('far', 'int'):
    r0, v0 = wrest(rest['CRUST1.0'], Tc1, M[k], W[k]); R0[k] = r0
    print(f"\n  {k}: R0 (CRUST1.0 rest, CRUST1.0 bins) {r0:+.0f} ({v0[0]:+.0f} / {v0[1]:+.0f})")
    rx, vx = wrest(rest['CRUST1.0'], TcS, M[k], W[k])
    print(f"     Q1 R_x (CRUST1.0 rest, Szwillus bins) {rx:+.0f} ({vx[0]:+.0f} / {vx[1]:+.0f}); |R_x|/|R0| {abs(rx)/abs(r0):.2f}")
    rs, vs = wrest(rest['Szwillus'], TcS, M[k], W[k])
    print(f"        (Szwillus rest, Szwillus bins) {rs:+.0f} ({vs[0]:+.0f} / {vs[1]:+.0f}); "
          f"(Szwillus rest, CRUST1.0 bins) {wrest(rest['Szwillus'], Tc1, M[k], W[k])[0]:+.0f}")
    for prod in ('SL2013sv', 'CAM2016', '3D2015-07Sv', 'SLNAAFSA'):
        L = E['L'] if prod == 'SL2013sv' else product_on(prod)
        for cap in (True, False):
            if prod == 'SL2013sv' and cap:
                continue
            r = z-ct1-cterm(L, cap)
            rr, vv = wrest(np.where(np.isfinite(L), r, np.nan), Tc1, M[k], W[k])
            Lb = [np.nanmean(np.where(M[k] & (Tc1 >= lo) & (Tc1 < hi), L, np.nan)) for lo, hi in BINS]
            print(f"     Q2 {prod:11} {'capped' if cap else 'uncapped':8} {rr:+.0f} ({vv[0]:+.0f} / {vv[1]:+.0f}); "
                  f"|R|/|R0| {abs(rr)/abs(r0):.2f}; mean L {Lb[0]:.0f} / {Lb[1]:.0f} km, share above the cap "
                  f"{np.mean(L[M[k] & (Tc1 >= 35e3) & (Tc1 < 45e3)] > TOP):.2f}")

# Q3: pass 157's split with Earth binned on Szwillus
print('\nQ3. far land below 200 m: split mix / height (model 0 Myr, six seeds) with Earth binned on CRUST1.0 and on Szwillus')
sm, fm = [], []
for sd in C.SEEDS:
    P = C.planet(sd, 't+0000.0', ARM)
    zz = P['zd']-P['sea']; f = far_mask(zz, np.ones(g.size, bool)) & P['cont']; A = a[f].sum()
    sm.append([a[f & (P['T'] >= lo*1e3) & (P['T'] < hi*1e3)].sum()/A for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    fm.append([a[f & (P['T'] >= lo*1e3) & (P['T'] < hi*1e3) & (zz < 200)].sum()/max(a[f & (P['T'] >= lo*1e3) & (P['T'] < hi*1e3)].sum(), 1e-30)
               for lo, hi in zip(EDGES[:-1], EDGES[1:])])
sm, fm = np.mean(sm, 0), np.mean(fm, 0)
for lab, Tc in (('CRUST1.0', Tc1), ('Szwillus', TcS)):
    A = a[far].sum()
    se = np.array([a[far & (Tc >= lo*1e3) & (Tc < hi*1e3)].sum()/A for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    fe = np.array([a[far & (Tc >= lo*1e3) & (Tc < hi*1e3) & (z < 200)].sum()/max(a[far & (Tc >= lo*1e3) & (Tc < hi*1e3)].sum(), 1e-30)
                   for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    mix, height = ((sm-se)*fe).sum(), (sm*(fm-fe)).sum()
    print(f"  Earth on {lab}: shares {' '.join(f'{x:.3f}' for x in se)}; below 200 m {' '.join(f'{x:.2f}' for x in fe)}")
    print(f"     gap {100*(mix+height):+.1f} = mix {100*mix:+.1f} + height {100*height:+.1f} points")
print(f"  model shares {' '.join(f'{x:.3f}' for x in sm)}; below 200 m {' '.join(f'{x:.2f}' for x in fm)}")
