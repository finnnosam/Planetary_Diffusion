"""Pass 117 (rule.md): the land's middle over its low side, split by column term, planet against Earth on the same law.
Run from the repo root. Land slices by the land's own elevation rank: low p05-15, middle p45-55, high p85-95; a term's
contrast is its middle mean minus its low mean (high minus middle beside it); the terms add exactly to the elevation.
Planet: window -40 ... 0 Myr (nine snapshots), mean per seed, six development seeds; the default and control C paired.
Earth: ETOPO land, ice out; lithosphere term from seismic L (main), class-age L and full-land 1-degree cells beside."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C
from planet_landscape import graph_landscape as gl
from planet_reviews.crust_review import run_params

SW = 'outputs/planet-calibration/sweep-20261128-125543/'
ARMS = {'default': SW+'therm_read-nearest', 'C': SW+'therm_read-remap'}
TAGS = [f't{t:+07.1f}' for t in range(-40, 1, 5)]
SEEDS = list(range(1001, 1007))
SL = {'low': (.05, .15), 'mid': (.45, .55), 'high': (.85, .95)}
TERMS = ['z', 'airy', 'dens', 'sedc', 'cterm', 'rest']          # planet rest = dyn + flexure/water; Earth rest = residual
EXTRA = ['dyn', 'flex', 'T_km', 'sed_m', 'L_km']
NAMES = dict(z='elevation', airy='Airy crust', dens='densification', sedc='sediment', cterm='lithosphere', rest='rest',
             dyn='  of which dyn', flex='  of which flexure', T_km='crust, km', sed_m='sediment, m', L_km='L, km')


def far_mask(g, land, valid):
    nb = g.nbr.copy(); bad = nb < 0; nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
    coast_w = ~land & land[nb].any(1)
    d = gl.distance_to(coast_w, g.nbr, g.dist, 301e3)
    return land & valid & (d >= 300e3)


def slices(z, a, m, cols):
    q = {k: C.wq(z[m], a[m], v) for k, v in SL.items()}
    out = {}
    for k, (q0, q1) in q.items():
        s = m & (z >= q0) & (z <= q1)
        out[k] = {c: C.wmean(v[s], a[s]) for c, v in cols.items()}
    return out


def planet_read(arm, seed, tag):
    P = C.planet(seed, tag, arm)
    z = P['zd']-P['sea']; land = (z > 0) & P['cont']
    cols = {'z': z, 'airy': P['airy'], 'dens': P['dens'], 'sedc': P['sedc'], 'cterm': P['cterm'],
            'rest': P['dyn']+P['rest']-P['sea'], 'dyn': P['dyn'], 'flex': P['rest'],
            'T_km': P['T']/1e3, 'sed_m': P['sh'], 'L_km': np.nan_to_num(P['L'], nan=C.lt.LAMB_REF_KM)}
    # the sea enters 'rest' as a constant, so it cancels in every contrast
    far = far_mask(P['g'], z > 0, np.ones(z.size, bool)) & P['cont']
    return slices(z, P['a'], land, cols), slices(z, P['a'], far, cols)


def contrast(r, hi='mid', lo='low'):
    return {c: r[hi][c]-r[lo][c] for c in r[hi]}


def main():
    p = run_params(ARMS['default']+'/seed1001')
    e = C.earth(p); a = e['a']; z = e['z']
    cell = np.clip((90-e['lat']).astype(int), 0, 179)*360+np.clip((e['lon']+180).astype(int), 0, 359)
    lf = np.bincount(cell, weights=(z > 0)*a, minlength=64800)/np.maximum(np.bincount(cell, weights=a, minlength=64800), 1e-9)
    land_e = (z > 0) & ~e['ice']
    far_e = far_mask(e['g'], z > 0, ~e['ice'])
    EARTH = {}
    for cname in ('c_seis', 'c_age'):
        for dom, m in (('all land', land_e), ('full-land cells', land_e & (lf[cell] >= .9)), ('far land', far_e)):
            ok = m & np.isfinite(e[cname])
            cols = {'z': z, 'airy': e['airy'], 'dens': e['dens'], 'sedc': e['sedc'], 'cterm': e[cname],
                    'rest': z-(e['airy']+e['dens']+e['sedc']+e[cname]), 'dyn': np.nan*z, 'flex': np.nan*z,
                    'T_km': e['Tc']/1e3, 'sed_m': e['S'], 'L_km': e['L']}
            EARTH[(cname, dom)] = slices(z, a, ok, cols)
    PL = {arm: {'land': [], 'far': []} for arm in ARMS}
    for arm, path in ARMS.items():
        for s in SEEDS:
            rr = [planet_read(path, s, t) for t in TAGS]
            for i, dom in enumerate(('land', 'far')):
                PL[arm][dom].append({k: {c: float(np.mean([r[i][k][c] for r in rr])) for c in rr[0][i][k]} for k in SL})
    cols = TERMS+EXTRA
    for dom, edom in (('land', 'all land'), ('far', 'far land')):
        print(f'\n=== {dom}: slice means (planet default, six-seed mean of window means; Earth {edom}, seismic L)')
        print('  ' + f'{"":18}' + ''.join(f'{k:>22}' for k in SL))
        for c in cols:
            print('  ' + f'{NAMES[c]:18}' + ''.join(f'{np.mean([r[k][c] for r in PL["default"][dom]]):10.1f}{EARTH[("c_seis", edom)][k][c]:10.1f}  ' for k in SL))
        for hi, lo in (('mid', 'low'), ('high', 'mid')):
            print(f'\n  contrast {hi} - {lo}: planet default (sem), Earth, excess E (sem), share of X; C and default - C paired (sem)')
            pc = np.array([[contrast(r, hi, lo)[c] for c in cols] for r in PL['default'][dom]])
            cc = np.array([[contrast(r, hi, lo)[c] for c in cols] for r in PL['C'][dom]])
            ec = contrast(EARTH[('c_seis', edom)], hi, lo)
            X = pc[:, 0].mean()-ec['z']
            for j, c in enumerate(cols):
                m, sem = pc[:, j].mean(), pc[:, j].std(ddof=1)/np.sqrt(6)
                E = m-ec[c]; dd = pc[:, j]-cc[:, j]
                sh = f'{100*E/X:5.0f}%' if c in TERMS else '      '
                print(f'  {NAMES[c]:18} {m:8.1f} ({sem:5.1f}) {ec[c]:8.1f}  E {E:8.1f} ({sem:5.1f}) {sh}   C {cc[:, j].mean():8.1f}  d {dd.mean():7.1f} ({dd.std(ddof=1)/np.sqrt(6):5.1f})')
            if dom == 'land' and hi == 'mid':
                print('  per seed, E by term (default): ' + '; '.join(f'{s}: ' + ' '.join(f'{pc[i, j]-ec[c]:.0f}' for j, c in enumerate(TERMS)) for i, s in enumerate(SEEDS)))
    print('\n=== Earth alternatives, mid - low contrast by term')
    for key, R in EARTH.items():
        ec = contrast(R)
        print(f'  {key[0]:7} {key[1]:16} ' + '  '.join(f'{NAMES[c]} {ec[c]:.0f}' for c in TERMS))


if __name__ == '__main__':
    main()
