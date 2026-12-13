"""Analyze paired ten-step diagnostic runs. No pooling of worlds with historical Earth."""
import json
import sys
import numpy as np
from paired import DATA, SEEDS
from scripts.earth_history import read_earth
from planet_reviews.atlas_terrain import readings


def read(mode, seed):
    folder = DATA/f'{mode}-{seed or "earth"}'
    rows = list(map(json.loads, (folder/'log.jsonl').read_text().splitlines()))
    assert len(rows) == 11 and all(r['t'] == rows[0]['t']+i for i, r in enumerate(rows))
    if mode == 'base' and seed:
        assert all(r['archive'] for r in rows[::5])
    rows = rows[1:]
    def series(k):
        return np.array([r.get(k, 0.) for r in rows])
    v = series('all_km3').sum(0)
    x = series('extreme_km3').sum(0)
    front = 'shared_extreme_km3' in rows[0]
    excess = series('excess_km3')
    j = series('prior_m').argmax()
    a = dict(volume=v.tolist(), extreme=x.tolist(), hits=int(series('high').sum()),
             peak=float(max(series('peak'))), minimum=float(min(series('minimum'))),
             prior=float(max(series('prior_m'))), prior_step=int(j+1), cut=float(max(series('cut_m'))),
             erosion=float(series('removal_km3').sum()), excess=float(excess.sum()),
             hidden=series('hidden_km2').tolist(), closure=float(series('closure').max()),
             crust=float(series('crust_km3').sum()), sediment=float(series('sed_km3').sum()),
             unread=float(series('unread_km3').sum()), held=int(series('held_cells').sum()),
             largest=max((r['top'][0] for r in rows if r['top']), key=lambda r: r['depth_m']))
    if front:
        a.update(shared=float(series('shared_extreme_km3').sum()), span=float(series('max_span_km').max()),
                 largest_pool=int(series('max_pool').max()), over300=float(series('over_300_km3').sum()/v.sum()),
                 shared_unread=float(series('shared_unread_km3').sum()))
    a['terrain'] = {}
    for t in (5, 10):
        with np.load(folder/f'{t}.npz') as f:
            a['terrain'][t] = readings(f['z'])
    return a


def compare(base, a):
    hidden = max(np.subtract(a['hidden'], base['hidden']))/510.065e6
    good = (a['minimum'] > 0 and a['peak'] <= max(8850, base['peak']) and hidden < .01 and
            a['closure'] < 1e-6 and base['closure'] < 1e-6)
    def change(k):
        return 100*(a[k]/base[k]-1) if base[k] else None
    a.update(extra_hidden=float(hidden), integrity=bool(good),
             passed=bool(good and base['excess'] > 0 and a['excess'] <= .75*base['excess'] and
                         a['erosion'] <= base['erosion']))
    return [change(k) for k in ('excess', 'erosion', 'prior', 'cut')]


def terrain(r):
    return [r['land_pct'], r['median_m'], r['bands_pct_land'][0], r['above_1km_pct_land'],
            r['dry_step_m'], r['small_islands'], r['enclosed']]


def main(modes):
    result = {}
    for seed in SEEDS:
        data = {m: read(m, seed) for m in modes}
        result[seed] = data
        b = data['base']
        x = np.array(b['extreme'])
        v = np.array(b['volume'])
        r = b['largest']
        print(seed, 'all, extreme, tiny %, confined %, max m, patch, footprint, excess, erosion',
              *np.round([v.sum(), x.sum(), 100*x[1]/x.sum(), 100*x[2]/x.sum(), r['depth_m'],
                         r['patch'], r['footprint'], b['excess'], b['erosion']], 2))
        for mode, a in data.items():
            if mode == 'base':
                continue
            delta = compare(b, a)
            print(' ', mode, 'held', a['held'], 'integrity', a['integrity'], 'pass', a['passed'],
                  'excess, erosion, prior, cut %', [round(k, 3) if k is not None else None for k in delta])
            if 'shared' in a:
                print('  frozen %', round(100*(a['shared']/sum(a['extreme'])-1), 2),
                      'span', round(a['span']), 'over300 %', round(100*a['over300'], 2))
    for kind in ['raw', 'marine']:
        print(kind, 'land %, median m, low %, high %, step m, islands, enclosed')
        for m in modes:
            vals = {s: np.mean([terrain(x[kind]) for x in result[s][m]['terrain'].values()], axis=0) for s in SEEDS}
            print(m, 'Earth', np.round(vals[0], 2), 'generated', np.round(np.mean([vals[s] for s in SEEDS[1:]], axis=0), 2))
        print('reference', np.round(np.mean([terrain(readings(read_earth(t))[kind]) for t in [15, 10]], axis=0), 2))
    if 'local' in modes:
        pair = result[0]
        variants = ['retain', 'both']+(['combined'] if 'balanced' in modes else [])
        for m in variants:
            pair[m] = read(m, 0)
            if m != 'retain':
                print('After retaining grids', m, compare(pair['retain'], pair[m]))
            a = pair[m]
            print(m, a['prior'], a['excess'], a['erosion'])
            for kind in ['raw', 'marine']:
                print(kind, np.round(np.mean([terrain(x[kind]) for x in a['terrain'].values()], axis=0), 2))
    (DATA/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main(sys.argv[1:] or ['base', 'hold', 'front', 'local', 'balanced'])
