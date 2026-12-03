r"""Pass 133 (journal 188; corrected in pass 134, journal 189 sec. 0): the crust-lithosphere pairing on matched settings, Earth against the planet (step 1), and the
map's response when the planet's own L values are re-paired with its crust to Earth's within-setting correlation
(step 2). The rule is in journal 188 sec. 1. Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p133-lpair\lpair.py [arm]

Settings: distance band from the continent's edge (BANDS_KM) x active (Earth: CRUST1.0 class age 33 Ma; planet:
orogeny age <= 66 Myr) / stable. Crust is crystalline. Planet L = lithosphere.thickness_km(lithosphere age)."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C                                              # noqa: E402
from planet_landscape import graph_landscape as gl              # noqa: E402
from planet_reviews.geography import Geo, marine_surface       # noqa: E402
from planet_tectonics import lithosphere as lt                  # noqa: E402
from planet_tectonics.isostasy import sea_level_for_volume      # noqa: E402

ARM = sys.argv[1] if len(sys.argv) > 1 else 'outputs/planet-calibration/sweep-20261202-180712/kernel_units-column'
SEEDS = list(C.SEEDS)
TAGS = [f't{t:+07.1f}' for t in range(-40, 1, 5)]
BANDS_KM = (0., 200., 500., 1000., np.inf)
NAMES = [f'{int(lo)}-{"" if hi == np.inf else int(hi)}' for lo, hi in zip(BANDS_KM[:-1], BANDS_KM[1:])]
SETTINGS = [(b, act) for act in (False, True) for b in range(len(BANDS_KM)-1)]
GEO_KEYS = ('land', 'lowflat4', 'far300', 'low_far300', 'low_far300_sea')
SMOOTH = 4


def nscore(x, w):
    """Area-weighted normal scores, tied values sharing their mean rank."""
    from statistics import NormalDist
    o = np.argsort(x, kind='stable'); xs = x[o]; ws = w[o]
    cw = np.cumsum(ws); u = (cw-.5*ws)/cw[-1]
    _, start, cnt = np.unique(xs, return_index=True, return_counts=True)
    grp = np.repeat(np.arange(start.size), cnt)
    um = np.bincount(grp, weights=u*ws)/np.bincount(grp, weights=ws)
    out = np.empty(x.size); out[o] = um[grp]
    inv = np.vectorize(NormalDist().inv_cdf)
    return inv(np.clip(out, 1e-6, 1-1e-6))


def rho(zx, zy, w):
    return float(np.sum(w*zx*zy)/np.sqrt(np.sum(w*zx**2)*np.sum(w*zy**2)))


def slope(x, y, w):
    xm, ym = np.average(x, weights=w), np.average(y, weights=w)
    return float(np.sum(w*(x-xm)*(y-ym))/np.sum(w*(x-xm)**2))


def setting_of(dist_m, active):
    b = np.clip(np.searchsorted(BANDS_KM, dist_m/1e3, side='right')-1, 0, len(BANDS_KM)-2)
    return b, active


def smooth_on(x, valid, nb, k=SMOOTH):
    """k passes of the eight-neighbour mean over valid nodes only."""
    x = np.where(valid, x, 0.); v = valid.astype(float)
    for _ in range(k):
        s = x+x[nb].sum(1); n = v+v[nb].sum(1)
        x = np.where(valid, s/np.maximum(n, 1e-12), 0.)
    return x


def relation(T, L, w, sel):
    """Step 1's numbers on the nodes sel: area share placeholder, L p50, slope, rho."""
    if sel.sum() < 20:
        return None
    return dict(area=float(w[sel].sum()), Lp50=float(C.wq(L[sel], w[sel], .5)), slope=slope(T[sel], L[sel], w[sel]),
                rho=rho(nscore(T[sel], w[sel]), nscore(L[sel], w[sel]), w[sel]))


def nb_filled(g):
    nb = g.nbr.copy(); bad = nb < 0
    nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
    return nb


def earth_side():
    e = C.earth(); g = e['g']; a = e['a']; nb = nb_filled(g)
    whole = e['cont']                                 # CRUST1.0 continental, total >= 20 km (ice regions included)
    dist = gl.distance_to(~whole, g.nbr, g.dist)
    dom = whole & ~e['ice'] & np.isfinite(e['L'])
    Tc = e['Tc']/1e3; act = e['cage'] <= 33.
    band, _ = setting_of(dist, act)
    out = {'rho_all': {}, 'rel': {}, 'rel_smooth': {}}
    Ls = smooth_on(np.nan_to_num(e['L']), dom, nb); Ts = smooth_on(Tc, dom, nb)
    for b, ac in SETTINGS:
        s = dom & (band == b) & (act == ac)
        out['rho_all'][(b, ac)] = rho(nscore(Tc[s], a[s]), nscore(e['L'][s], a[s]), a[s]) if s.sum() > 20 else 0.
        k = s & (Tc >= 30) & (Tc < 45)
        for key, LL in (('raw', e['L']), ('clip', np.clip(e['L'], lt.LAMB_L_KM[0], lt.LAMB_L_KM[-1]))):
            out['rel'][(b, ac, key)] = relation(Tc, LL, a, k)
        out['rel_smooth'][(b, ac)] = relation(Ts, np.clip(Ls, lt.LAMB_L_KM[0], lt.LAMB_L_KM[-1]), a, k)
    k = dom & (Tc >= 30) & (Tc < 45)
    out['pooled'] = {key: relation(Tc, LL, a, k) for key, LL in
                     (('raw', e['L']), ('clip', np.clip(e['L'], lt.LAMB_L_KM[0], lt.LAMB_L_KM[-1])))}
    out['dom_area'] = float(a[dom].sum()); out['k_area'] = float(a[k].sum())
    return out


def repair(age, T, w, z_rho, tol=5e-4):
    """Re-pair ages with crust to correlation z_rho, keeping the area-weighted age distribution and the residual.
    Pass 134 correction (journal 189 sec. 0, Astra's review of pass 133): the correlation reached after dealing out the
    tied ages is checked, and the construction's correlation c is bisected until the reached one is within tol of
    z_rho (or the nearest reachable end). Returns (new ages, the planet's own rho, the reached rho)."""
    zT = nscore(T, w); L = age                      # L is monotonic in age: ranks of age are ranks of L
    zL = nscore(L, w)
    rp = float(np.clip(rho(zT, zL, w), -.999, .999))
    eps = (zL-rp*zT)/np.sqrt(1-rp**2)
    oa = np.argsort(age, kind='stable'); ca = np.cumsum(w[oa]); ca = (ca-.5*w[oa])/ca[-1]

    def deal(c):
        zn = c*zT+np.sqrt(1-c**2)*eps
        o = np.argsort(zn, kind='stable'); cw = np.cumsum(w[o]); un = np.empty(zn.size); un[o] = (cw-.5*w[o])/cw[-1]
        new = age[oa][np.clip(np.searchsorted(ca, un), 0, age.size-1)]
        return new, rho(zT, nscore(new, w), w)
    lo, hi = -.999, .999
    new_lo, r_lo = deal(lo); new_hi, r_hi = deal(hi)
    if z_rho <= r_lo:
        return new_lo, rp, r_lo
    if z_rho >= r_hi:
        return new_hi, rp, r_hi
    new, r = deal(z_rho)
    for _ in range(60):
        if abs(r-z_rho) <= tol:
            break
        c = .5*(lo+hi)
        new, r = deal(c)
        if r < z_rho:
            lo = c
        else:
            hi = c
    return new, rp, r


def relayer(zd, sea, dyn, cont, age, new_age, p):
    """The elevation change when the lithosphere term changes, by the model's own rule (surface.py: the term is
    water-loaded, x rho_m / (rho_m - rho_w), where the surface with the term and the dynamic field stands below the
    previous sea s0; here the snapshot's sea). Pass 134 correction: the wet test is re-made with the new term rather
    than taken from the old shoreline. The surface before the term, z_pre, is recovered from the old term and the
    old test (wet if that reading is consistent, else dry)."""
    rm, rw = p['rho_mantle'], p['rho_water']; f = rm/(rm-rw)
    dl0 = np.where(cont, lt.elevation_term(age, p), 0.); dl1 = np.where(cont, lt.elevation_term(new_age, p), 0.)
    pre_wet = zd-dyn-f*dl0                       # z_pre if the old term was water-loaded
    pre_dry = zd-dyn-dl0
    ok_wet = pre_wet+dl0+dyn < sea; ok_dry = pre_dry+dl0+dyn >= sea
    zpre = np.where(ok_dry, pre_dry, pre_wet)
    z1 = zpre+np.where(zpre+dl1+dyn < sea, f*dl1, dl1)+dyn
    # neither reading reproduces the snapshot (the run's s0 is the previous step's sea): the old factor is kept
    odd = ~ok_wet & ~ok_dry
    z1 = np.where(odd, zd+(dl1-dl0)*np.where(zd < sea, f, 1.), z1)
    return z1-zd


def planet_seed(args):
    seed, rho_e = args
    g = C.graph(); a = g.area; nb = nb_filled(g); geo = Geo(g)
    rows = []
    for tag in TAGS:
        P = C.planet(seed, tag, ARM); p = P['p']
        d = np.load(f'{ARM}/seed{seed}/snapshots/{tag}.npz')
        cont = P['cont']; age = P['age']; T = P['T']/1e3; zd = P['zd']; sea = P['sea']
        orog = d['orogeny_age_myr'].astype(float); act = orog <= 66.
        dist = gl.distance_to(~cont, g.nbr, g.dist)
        band, _ = setting_of(dist, act)
        dom = cont & np.isfinite(age)
        L = lt.thickness_km(np.nan_to_num(age), p)
        r = {'tag': tag, 'rel': {}, 'rel_smooth': {}, 'area': {}}
        Ls = smooth_on(L, dom, nb); Ts = smooth_on(T, dom, nb)
        for b, ac in SETTINGS:
            k = dom & (band == b) & (act == ac) & (T >= 30) & (T < 45)
            r['rel'][(b, ac)] = relation(T, L, a, k)
            r['rel_smooth'][(b, ac)] = relation(Ts, Ls, a, k)
        k = dom & (T >= 30) & (T < 45)
        r['pooled'] = relation(T, L, a, k); r['k_area'] = float(a[k].sum()); r['dom_area'] = float(a[dom].sum())
        # step 2: re-pair within each setting on all continental nodes with an age
        new_age = age.copy(); rp = {}; reached = {}
        for b, ac in SETTINGS:
            s = dom & (band == b) & (act == ac)
            if s.sum() < 20:
                continue
            new_age[s], rp[(b, ac)], reached[(b, ac)] = repair(age[s], T[s], a[s], rho_e[(b, ac)])
        r['rho_p_all'] = rp; r['rho_reached'] = reached
        r['ident'] = float(np.abs(relayer(zd, sea, P['dyn'], cont, age, age, p)).max())
        dz = relayer(zd, sea, P['dyn'], cont, age, new_age, p)
        V = float(np.sum(np.maximum(sea-zd, 0.)*a))
        s0 = sea_level_for_volume(zd, a, V); s1 = sea_level_for_volume(zd+dz, a, V)
        r['sea_check'] = s0-sea; r['dsea'] = s1-s0
        L1 = lt.thickness_km(np.nan_to_num(new_age), p)
        r['pooled_new'] = relation(T, L1, a, k)
        r['dL_area_mean'] = float(np.average(L1[dom]-L[dom], weights=a[dom]))
        for lab, z in (('before', zd-s0), ('after', zd+dz-s1)):
            land = z > 0
            r[f'p50_{lab}'] = float(C.wq(z[land], a[land], .5))
            mr = geo.measures(z); mm = geo.measures(marine_surface(z, g)[0])
            r[f'geo_{lab}'] = {k_: mr[k_] for k_ in GEO_KEYS}
            r[f'geom_{lab}'] = {k_: mm[k_] for k_ in GEO_KEYS}
        rows.append(r)
    return seed, rows


def main():
    E = earth_side()
    print(f'arm {ARM}\nseeds {SEEDS}; window {TAGS[0]} ... {TAGS[-1]}; settings: distance bands {NAMES} km x stable / '
          f'active; crust crystalline; step 1 on 30-45 km crust')
    with ProcessPoolExecutor(6) as ex:
        R = dict(ex.map(planet_seed, [(s, E['rho_all']) for s in SEEDS]))
    mean = lambda xs: float(np.mean(xs)) if len(xs) else float('nan')

    print('\n== Step 1: L against crystalline crust (30-45 km), by setting. Earth seismic L raw | clipped to the Lamb frame;'
          ' planet: per seed the mean over the window, then the six-seed mean (range)')
    print('setting | Earth area share | Earth L p50 raw / clip | Earth slope raw / clip km/km | Earth rho | '
          'planet area share | planet L p50 | planet slope | planet rho')

    def pl(b, ac, key, smooth=False):
        vals = []
        for s in SEEDS:
            v = [r['rel_smooth' if smooth else 'rel'][(b, ac)] for r in R[s]]
            v = [x[key] for x in v if x is not None]
            if v:
                vals.append(np.mean(v))
        return vals

    def plarea(b, ac):
        return [np.mean([(r['rel'][(b, ac)] or {'area': 0.})['area']/r['k_area'] for r in R[s]]) for s in SEEDS]
    for b, ac in SETTINGS:
        er, ec = E['rel'][(b, ac, 'raw')], E['rel'][(b, ac, 'clip')]
        nm = f'{NAMES[b]:>9s} km {"active" if ac else "stable"}'
        if er is None:
            print(f'{nm} | Earth too few nodes'); continue
        sl, rh, lp = pl(b, ac, 'slope'), pl(b, ac, 'rho'), pl(b, ac, 'Lp50')
        print(f'{nm} | {er["area"]/E["k_area"]:.3f} | {er["Lp50"]:.0f} / {ec["Lp50"]:.0f} | {er["slope"]:+.2f} / '
              f'{ec["slope"]:+.2f} | {er["rho"]:+.2f} | {mean(plarea(b, ac)):.3f} | {mean(lp):.0f} | '
              f'{mean(sl):+.2f} ({min(sl, default=np.nan):+.2f} ... {max(sl, default=np.nan):+.2f}) | '
              f'{mean(rh):+.2f} ({min(rh, default=np.nan):+.2f} ... {max(rh, default=np.nan):+.2f})')
    ps = [np.mean([r['pooled']['slope'] for r in R[s]]) for s in SEEDS]
    pr = [np.mean([r['pooled']['rho'] for r in R[s]]) for s in SEEDS]
    print(f'pooled (all settings): Earth slope raw {E["pooled"]["raw"]["slope"]:+.2f} / clip {E["pooled"]["clip"]["slope"]:+.2f}, '
          f'rho {E["pooled"]["raw"]["rho"]:+.2f}; planet slope {mean(ps):+.2f} (per seed ' + ' '.join(f'{x:+.2f}' for x in ps)
          + f'), rho {mean(pr):+.2f}')
    print(f'\nscale check ({SMOOTH} passes of the eight-neighbour mean on L and crust, both worlds; Earth L clipped): '
          'setting | Earth slope / rho | planet slope / rho')
    for b, ac in SETTINGS:
        es = E['rel_smooth'][(b, ac)]
        if es is None:
            continue
        print(f'  {NAMES[b]:>9s} km {"active" if ac else "stable"} | {es["slope"]:+.2f} / {es["rho"]:+.2f} | '
              f'{mean(pl(b, ac, "slope", True)):+.2f} / {mean(pl(b, ac, "rho", True)):+.2f}')

    print('\n== Step 2: the planet\'s L re-paired to Earth\'s within-setting rho (all continental crust in the setting)')
    print('setting | Earth rho_E | planet rho_P (six-seed mean of window means) | reached after re-pairing, every snapshot')
    for b, ac in SETTINGS:
        v = [np.mean([r['rho_p_all'][(b, ac)] for r in R[s] if (b, ac) in r['rho_p_all']]) for s in SEEDS]
        got = [r['rho_reached'][(b, ac)] for s in SEEDS for r in R[s] if (b, ac) in r['rho_reached']]
        print(f'  {NAMES[b]:>9s} km {"active" if ac else "stable"} | {E["rho_all"][(b, ac)]:+.3f} | {mean(v):+.2f} | '
              f'reached {min(got):+.3f} ... {max(got):+.3f} (largest miss {max(abs(x-E["rho_all"][(b, ac)]) for x in got):.4f})')
    print(f'self-check: the elevation change with the ages unchanged, max |.| '
          f'{max(r["ident"] for s in SEEDS for r in R[s]):.2e} m')
    print(f'self-check: the re-solved sea at the run\'s volume less the snapshot\'s sea, max |.| '
          f'{max(abs(r["sea_check"]) for s in SEEDS for r in R[s]):.3f} m')
    rows = []
    for s in SEEDS:
        end = R[s][-1]
        assert end['tag'] == 't+0000.0'
        d = dict(seed=s, p50=end['p50_after']-end['p50_before'], p50_0=end['p50_before'],
                 m_low=mean([r['geom_after']['low_far300']-r['geom_before']['low_far300'] for r in R[s]]),
                 m_low0=mean([r['geom_before']['low_far300'] for r in R[s]]),
                 r_low=mean([r['geo_after']['low_far300']-r['geo_before']['low_far300'] for r in R[s]]),
                 land=mean([r['geo_after']['land']-r['geo_before']['land'] for r in R[s]])*100,
                 flat=mean([r['geo_after']['lowflat4']-r['geo_before']['lowflat4'] for r in R[s]]),
                 mflat=mean([r['geom_after']['lowflat4']-r['geom_before']['lowflat4'] for r in R[s]]),
                 dsea=mean([r['dsea'] for r in R[s]]), dL=mean([r['dL_area_mean'] for r in R[s]]),
                 sl0=mean([r['pooled']['slope'] for r in R[s]]), sl1=mean([r['pooled_new']['slope'] for r in R[s]]))
        rows.append(d)
    print('\nper seed, re-paired minus as run (land median at 0 Myr; the rest window means):')
    print('seed | land median m (as run) | marine far low land pts (as run) | raw far low land pts | land pts | '
          'low flat interior raw / marine pts | sea m | mean L change km | slope on 30-45 km as run -> re-paired')
    for d in rows:
        print(f'{d["seed"]} | {d["p50"]:+.0f} ({d["p50_0"]:.0f}) | {d["m_low"]:+.2f} ({d["m_low0"]:.1f}) | {d["r_low"]:+.2f} | '
              f'{d["land"]:+.2f} | {d["flat"]:+.2f} / {d["mflat"]:+.2f} | {d["dsea"]:+.1f} | {d["dL"]:+.2f} | '
              f'{d["sl0"]:+.2f} -> {d["sl1"]:+.2f}')
    p50 = np.array([d['p50'] for d in rows]); ml = np.array([d['m_low'] for d in rows])
    print(f'mean: land median {p50.mean():+.1f} m (sd {p50.std(ddof=1):.1f}; gap 155, a quarter 39); marine far low land '
          f'{ml.mean():+.2f} pts (sd {ml.std(ddof=1):.2f}; gap 9.4, a quarter 2.35)')
    med_mat = p50.mean() <= -38.75 and (p50 < 0).sum() >= 5
    low_mat = ml.mean() >= 2.35 and (ml > 0).sum() >= 5
    wrong = (p50.mean() >= 38.75 and (p50 > 0).sum() >= 5) or (ml.mean() <= -2.35 and (ml < 0).sum() >= 5)
    call = ('the pairing works against the target' if wrong else 'the pairing explains a material share'
            if med_mat and low_mat else 'mixed' if med_mat or low_mat else 'slope only')
    print(f'rule: median material {med_mat} ({int((p50 < 0).sum())} of 6 lower); marine far low land material {low_mat} '
          f'({int((ml > 0).sum())} of 6 higher) -> "{call}"')


if __name__ == '__main__':
    main()
