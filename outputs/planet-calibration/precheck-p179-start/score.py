"""Score the start and dates not used in the fit."""
import json
import numpy as np
from planet_earth.reference import ice_mask
from planet_reviews.geography import marine_surface, wmedian
from scripts.earth_start import comparison, start_warnings, land_errors
from starts import OUT, modern, CubeSphere, read_earth, equirect_nodes, reduce_grid


def modern_reading(g, ref, z):
    area = g.area*(~ice_mask(g))
    def stats(x):
        a = area[x > 0]
        return dict(land_pct=100*a.sum()/area.sum(), median_m=wmedian(x[x > 0], a),
                    above_1km_pct_land=100*area[x > 1000].sum()/a.sum())
    row = dict(Earth={}, model={}, land_errors={})
    for mode in ('raw', 'marine'):
        if mode == 'marine':
            ref, z = (marine_surface(x, g)[0] for x in (ref, z))
        row['Earth'][mode], row['model'][mode] = stats(ref), stats(z)
        row['land_errors'][mode] = land_errors(ref, z, area)
    return row


def show(label, row):
    for k in ('raw', 'marine'):
        x, y = (row[key][k] for key in ('Earth', 'model'))
        vals = [v[key] for key in ('land_pct','median_m','above_1km_pct_land') for v in (x,y)]
        print(label, k, *(round(float(a), 3) for a in [*vals, *row['land_errors'][k].values()]))


if __name__ == '__main__':
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    _, ref = modern(g)
    data = {}
    for name in ('control','local','exchange','margin'):
        data[name] = d = {}
        show(name+' today', d.setdefault('modern', modern_reading(g, ref, np.load(OUT/('modern-'+name)/'z.npy'))))
        folder = OUT/name
        fit = json.loads((folder/'initial.json').read_text())['relief']
        d['start'] = comparison(read_earth(250), reduce_grid(np.load(folder/'z.npy')[idx], 4))
        show(name+' 250', d['start']['1'])
        print('warnings', start_warnings(d['start']['1'], fit))
        if name == 'local':
            continue
        a, b = [np.load(folder/f'{mode}.npy') for mode in ('free', 'prescribed')]
        np.testing.assert_allclose(a[:2], b[:2], atol=.001, rtol=0)
        for mode, maps in zip(('free','prescribed'), (a,b)):
            d[mode] = {}
            records = json.loads((folder/f'{mode}.json').read_text())
            print('peak min water error', max(x['peak'] for x in records), min(x['minimum'] for x in records),
                  max(abs(x['water']-1.335e9) for x in records))
            for age in (245,240):
                d[mode][age] = comparison(read_earth(age), maps[250-age])
                show(f'{name} {mode} {age}', d[mode][age]['1'])
    (OUT/'score.json').write_text(json.dumps(data, indent=2, allow_nan=False))
