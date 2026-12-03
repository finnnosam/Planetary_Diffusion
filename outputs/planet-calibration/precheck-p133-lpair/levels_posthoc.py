r"""Pass 133 (journal 188 sec. 3), post hoc and reported only (written after the rule's call): the planet's L mapped,
within each setting of lpair.py, rank for rank onto Earth's L distribution there (seismic, clipped to the Lamb frame,
on all continental crust of the setting). Unlike step 2 this changes the L distribution: it asks what the planet's
L levels by setting (not its pairing) are worth on the map. Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p133-lpair\levels_posthoc.py"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, 'outputs/planet-calibration/precheck-p133-lpair')
import lpair as LP                                              # noqa: E402
from lpair import C, gl, lt, Geo, marine_surface, sea_level_for_volume   # noqa: E402

QQ = np.linspace(0, 1, 1001)


def earth_quantiles():
    e = C.earth(); g = e['g']; a = e['a']
    whole = e['cont']; dist = gl.distance_to(~whole, g.nbr, g.dist)
    dom = whole & ~e['ice'] & np.isfinite(e['L'])
    band, act = LP.setting_of(dist, e['cage'] <= 33.)
    Lc = np.clip(e['L'], lt.LAMB_L_KM[0], lt.LAMB_L_KM[-1])
    return {(b, ac): C.wq(Lc[dom & (band == b) & (act == ac)], a[dom & (band == b) & (act == ac)], QQ)
            for b, ac in LP.SETTINGS}


def seed_run(args):
    seed, EQ, which = args
    g = C.graph(); a = g.area; geo = Geo(g); out = []
    for tag in LP.TAGS:
        P = C.planet(seed, tag, LP.ARM); p = P['p']
        d = np.load(f'{LP.ARM}/seed{seed}/snapshots/{tag}.npz')
        cont = P['cont']; age = P['age']; zd = P['zd']; sea = P['sea']
        act = d['orogeny_age_myr'].astype(float) <= 66.
        band, _ = LP.setting_of(gl.distance_to(~cont, g.nbr, g.dist), act)
        dom = cont & np.isfinite(age)
        L = lt.thickness_km(np.nan_to_num(age), p); Ln = L.copy()
        for b, ac in LP.SETTINGS:
            if which is not None and (b, ac) not in which:
                continue
            s = dom & (band == b) & (act == ac)
            if s.sum() < 20:
                continue
            w = a[s]; o = np.argsort(L[s], kind='stable'); cw = np.cumsum(w[o]); u = np.empty(s.sum())
            u[o] = (cw-.5*w[o])/cw[-1]
            Ln[s] = np.interp(u, QQ, EQ[(b, ac)])
        new_age = np.where(dom, lt.age_of_thickness(Ln, p), age)
        rm, rw = p['rho_mantle'], p['rho_water']
        dz = (np.where(dom, lt.elevation_term(new_age, p), 0.)-np.where(dom, lt.elevation_term(age, p), 0.)) * \
            np.where(zd < sea, rm/(rm-rw), 1.)
        V = float(np.sum(np.maximum(sea-zd, 0.)*a))
        s0 = sea_level_for_volume(zd, a, V); s1 = sea_level_for_volume(zd+dz, a, V)
        r = {'tag': tag, 'dsea': s1-s0, 'dL': float(np.average(Ln[dom]-L[dom], weights=a[dom]))}
        for lab, z in (('b', zd-s0), ('a', zd+dz-s1)):
            land = z > 0
            r['p50'+lab] = float(C.wq(z[land], a[land], .5))
            r['m'+lab] = geo.measures(marine_surface(z, g)[0])['low_far300']
        out.append(r)
    return seed, out


def main():
    EQ = earth_quantiles()
    for label, which in (('every setting', None),
                         ('stable >= 1,000 km only', {(3, False)}),
                         ('every setting but stable >= 1,000 km', {s for s in LP.SETTINGS if s != (3, False)})):
        with ProcessPoolExecutor(6) as ex:
            R = dict(ex.map(seed_run, [(s, EQ, which) for s in LP.SEEDS]))
        p50 = np.array([R[s][-1]['p50a']-R[s][-1]['p50b'] for s in LP.SEEDS])
        ml = np.array([np.mean([r['ma']-r['mb'] for r in R[s]]) for s in LP.SEEDS])
        dL = np.array([np.mean([r['dL'] for r in R[s]]) for s in LP.SEEDS])
        ds = np.array([np.mean([r['dsea'] for r in R[s]]) for s in LP.SEEDS])
        print(f'{label}: land median at 0 Myr {p50.mean():+.0f} m (per seed ' + ' '.join(f'{x:+.0f}' for x in p50)
              + f'); marine far low land {ml.mean():+.2f} pts (' + ' '.join(f'{x:+.2f}' for x in ml)
              + f'); mean L change {dL.mean():+.1f} km; sea {ds.mean():+.0f} m')


if __name__ == '__main__':
    main()
