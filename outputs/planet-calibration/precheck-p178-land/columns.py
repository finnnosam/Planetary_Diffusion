"""Decompose actual endpoint elevations and trace matched interior samples through time."""
import json
import numpy as np
from planet_reviews.geography import marine_surface
from planet_earth.reference import ice_mask
from planet_tectonics.lithosphere import elevation_term, water_loaded_term
from recover import OUT, AGES, ROOT, restored
from shore import regions
from modern import earth


TERMS = ('reference', 'crust', 'sediment', 'thermal', 'dynamic', 'water')


def load(s, t):
    with np.load(OUT/f'surface{t:03}.npz') as d:
        s.t = float(d['t'])
        assert s.t == -t
        s.world = {k: d[k] for k in ('cont', 'thick', 'therm', 'sed', 'born')}
        s.sea_level = float(d['loading'])
        s.dyn = d['dyn']
        z, _, sea = s.surface()
        np.testing.assert_allclose(z, d['z'], atol=.01, rtol=0)
        assert abs(sea-float(d['sea'])) < .01
        np.testing.assert_allclose(np.maximum(-z, 0)@s.g.area/1e9, s.p['water_volume_km3'], rtol=1e-9)
        return z, sea


def decompose(s, t):
    z, level = load(s, t)
    w, p = s.world, s.p
    c = w['cont']
    assert p['lithosphere'] == 'thermal_age' and p['mantle_water_rule'] == 'lagged'
    normal = np.where(c, p['cont_ref_thick_m'], w['thick'])
    clean = np.where(c, 0., w['sed'])
    def base(thick, sed):
        h, _, sea = s.surface(thick, sed)
        return h+sea
    dyn = s.dyn
    try:
        p['lithosphere'] = 'none'
        s.dyn = np.zeros_like(dyn)
        neutral = base(normal, clean)
        crust = base(w['thick'], clean)
        cover = base(normal, w['sed'])
        full = base(w['thick'], w['sed'])
    finally:
        s.dyn = dyn
        p['lithosphere'] = 'thermal_age'
    dl = np.where(c, elevation_term(s.t-w['therm'], p), 0.)
    terms = dict(reference=neutral, crust=((crust-neutral)+(full-cover))/2,
                 sediment=((cover-neutral)+(full-crust))/2,
                 thermal=water_loaded_term(full, dl, p, dyn, s.sea_level),
                 dynamic=dyn, water=np.full_like(z, -level))
    np.testing.assert_allclose(sum(terms.values()), z, atol=.01, rtol=0)
    return dict(**terms, z=z, marine=marine_surface(z, s.g)[0], thick=w['thick'], sed=w['sed'],
                age=s.t-w['therm'], inside=regions(s.g, c)['interior'])


def summarize(g, a, common, strict):
    result = {}
    for sample, cohort in [('all', common), ('strict', strict)]:
        for mode in ['z', 'marine']:
            h = a[mode]
            land = h > 0
            wet = cohort & ~land[-1]
            areas = dict(new=wet & land[0], old=wet & ~land[0],
                         stayed=cohort & land.all(axis=0), emerged=cohort & ~land[0] & land[-1],
                         dry_ends=cohort & land[0] & land[-1])
            size = g.area[cohort].sum()/1e12
            fraction = g.area[areas['old']].sum()/g.area[wet].sum()
            entry = dict(size=size, old_fraction=fraction, groups={})
            print(sample, mode, 'area Mkm2', round(size, 2), 'already wet %', round(fraction*100, 2))
            for name, mask in areas.items():
                weights = g.area[mask]
                assert weights.size
                values = {k: np.average(x[:, mask], weights=weights, axis=1).tolist()
                          for k, x in a.items() if k != 'inside'}
                delta = {k: v[-1]-v[0] for k, v in values.items()}
                np.testing.assert_allclose(sum(delta[k] for k in TERMS), delta['z'], atol=.01)
                entry['groups'][name] = dict(size=weights.sum()/1e12, means=values, delta=delta)
                if name in ('new','old','stayed','emerged'):
                    print(name, round(weights.sum()/1e12, 2), 'z endpoints', *np.round([values['z'][0], values['z'][-1]]),
                          'delta reference crust sed thermal dyn water thickness cover',
                          *np.round([delta[k] for k in (*TERMS, 'thick', 'sed')]))
            result[sample+'_'+mode] = entry
    return result


def main():
    s, _ = restored(ROOT, None, True)
    g = s.g
    with np.load(OUT/'paths.npz') as f:
        track, approx = f['track'], f['approximate']
    rows = []
    for age, j in zip(AGES, track, strict=True):
        fields = decompose(s, age)
        rows.append({k: v[j] for k, v in fields.items()})
    values = {k: np.stack([row[k] for row in rows]) for k in rows[0]}
    h, c, _ = earth(g)
    common = values['inside'].all(axis=0)
    strict = common & (approx == 0) & (regions(g, c)['interior'] & ~ice_mask(g) & (h > 0))[track[-1]]
    result = summarize(g, values, common, strict)
    (OUT/'columns.json').write_text(json.dumps(result, indent=2, allow_nan=False))
    np.savez_compressed(OUT/'cohorts.npz', common=common, strict=strict, z=values['z'], marine=values['marine'])


if __name__ == '__main__':
    main()
