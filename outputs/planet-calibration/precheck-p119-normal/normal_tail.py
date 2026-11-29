"""Pass 119 (rule.md): land on 35-45 km crystalline crust, its low tail (lowest quarter by elevation within the class)
split by column term, planet (today's default, window, six development seeds) against Earth on the same law. Run from
the repo root."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C
from planet_reviews.crust_review import run_params

ARM = 'outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest'
TAGS = [f't{t:+07.1f}' for t in range(-40, 1, 5)]
SEEDS = list(range(1001, 1007))
TERMS = ['z', 'airy', 'dens', 'sedc', 'cterm', 'rest', 'sea']
NAMES = dict(z='height above sea', airy='Airy crust', dens='densification', sedc='sediment', cterm='lithosphere',
             rest='rest', sea='sea', dyn='  of which dyn', flex='  of which flexure', L='L, km', S='sediment, m',
             T='crust, km')
EXTRA = ['dyn', 'flex', 'L', 'S', 'T']
Q = [.10, .25, .50, .75]


def read(z, a, m, cols):
    zt = C.wq(z[m], a[m], .25)
    tail = m & (z <= zt)
    med = m & (z >= C.wq(z[m], a[m], .45)) & (z <= C.wq(z[m], a[m], .55))
    out = {'tail': {c: C.wmean(v[tail], a[tail]) for c, v in cols.items()},
           'median': {c: C.wmean(v[med], a[med]) for c, v in cols.items()},
           'q': list(C.wq(z[m], a[m], Q)), 'below200': float(a[m & (z < 200)].sum()/a[m].sum()),
           'share_of_land': None}
    return out


def planet(seed, tag, lo, hi):
    P = C.planet(seed, tag, ARM)
    z = P['zd']-P['sea']; land = (z > 0) & P['cont']
    m = land & (P['T'] >= lo*1e3) & (P['T'] < hi*1e3)
    cols = {'z': z, 'airy': P['airy'], 'dens': P['dens'], 'sedc': P['sedc'], 'cterm': P['cterm'],
            'rest': P['dyn']+P['rest'], 'sea': 0*z-P['sea'], 'dyn': P['dyn'], 'flex': P['rest'],
            'L': np.nan_to_num(P['L'], nan=C.lt.LAMB_REF_KM), 'S': P['sh'], 'T': P['T']/1e3}
    r = read(z, P['a'], m, cols)
    r['share_of_land'] = float(P['a'][m].sum()/P['a'][land].sum())
    return r


def main():
    e = C.earth(run_params(ARM+'/seed1001')); a = e['a']; z = e['z']
    cell = np.clip((90-e['lat']).astype(int), 0, 179)*360+np.clip((e['lon']+180).astype(int), 0, 359)
    lf = np.bincount(cell, weights=(z > 0)*a, minlength=64800)/np.maximum(np.bincount(cell, weights=a, minlength=64800), 1e-9)
    land = (z > 0) & ~e['ice']
    E = {}
    for (cl, lo, hi) in (('35-45', 35, 45), ('33-47', 33, 47)):
        for dom, dm in (('all land', land), ('full-land cells', land & (lf[cell] >= .9))):
            for cn in ('c_seis', 'c_age'):
                m = dm & (e['Tc'] >= lo*1e3) & (e['Tc'] < hi*1e3) & np.isfinite(e[cn])
                cols = {'z': z, 'airy': e['airy'], 'dens': e['dens'], 'sedc': e['sedc'], 'cterm': e[cn],
                        'rest': z-(e['airy']+e['dens']+e['sedc']+e[cn]), 'sea': 0*z, 'dyn': np.nan*z, 'flex': np.nan*z,
                        'L': e['L'], 'S': e['S'], 'T': e['Tc']/1e3}
                r = read(z, a, m, cols); r['share_of_land'] = float(a[m].sum()/a[dm & np.isfinite(e[cn])].sum())
                E[(cl, dom, cn)] = r
    for cl, lo, hi in (('35-45', 35, 45), ('33-47', 33, 47)):
        PS = []
        for s in SEEDS:
            rr = [planet(s, t, lo, hi) for t in TAGS]
            PS.append({'tail': {c: np.mean([r['tail'][c] for r in rr]) for c in rr[0]['tail']},
                       'median': {c: np.mean([r['median'][c] for r in rr]) for c in rr[0]['median']},
                       'q': np.mean([r['q'] for r in rr], 0), 'below200': np.mean([r['below200'] for r in rr]),
                       'share_of_land': np.mean([r['share_of_land'] for r in rr])})
        ek = E[(cl, 'all land', 'c_seis')]
        print(f'\n=== class {cl} km crystalline crust on land')
        print(f'  share of land: planet {np.mean([p["share_of_land"] for p in PS]):.3f}, Earth {ek["share_of_land"]:.3f}')
        print(f'  height above sea p10/p25/p50/p75: planet ' + ' / '.join(f'{v:.0f}' for v in np.mean([p["q"] for p in PS], 0))
              + '; Earth ' + ' / '.join(f'{v:.0f}' for v in ek['q']))
        print(f'  share below 200 m: planet {np.mean([p["below200"] for p in PS]):.3f} (sd {np.std([p["below200"] for p in PS], ddof=1):.3f}), Earth {ek["below200"]:.3f}')
        for part in ('tail', 'median'):
            X = np.array([p[part]['z'] for p in PS])-ek[part]['z']
            print(f'\n  {part}: planet (sem) | Earth | excess E (sem) | share of X   [X = {X.mean():.0f} m]')
            for c in TERMS+EXTRA:
                v = np.array([p[part][c] for p in PS]); se = v.std(ddof=1)/np.sqrt(6)
                Ek = v.mean()-ek[part][c]
                sh = f'{100*Ek/X.mean():5.0f}%' if c in TERMS else ''
                print(f'  {NAMES[c]:20} {v.mean():8.1f} ({se:5.1f}) | {ek[part][c]:8.1f} | {Ek:8.1f} ({se:5.1f}) {sh}')
            if part == 'tail':
                print('  per seed E (z airy dens sed lith rest sea): ' + '; '.join(
                    ' '.join(f'{p["tail"][c]-ek["tail"][c]:.0f}' for c in TERMS) for p in PS))
    print('\n=== Earth alternatives: the tail by term (m)')
    for k, r in E.items():
        print(f'  {k[0]} {k[1]:16} {k[2]:6} share {r["share_of_land"]:.3f} below200 {r["below200"]:.3f} | ' +
              '  '.join(f'{NAMES[c]} {r["tail"][c]:.0f}' for c in TERMS if c != 'sea'))


if __name__ == '__main__':
    main()
