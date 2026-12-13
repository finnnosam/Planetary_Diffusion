"""Window scores, exposure, common land and native continental interior."""
import json
import sys
import numpy as np

from ensemble import CASES, OUT, FIELDS
from scripts.earth_history import read_earth
from scripts.earth_motion import METRICS
from planet_reviews.atlas_terrain import readings, weights, wmedian

AGES = {250:[240,230,220,210],50:[40,30,20,10,0]}


def measure(window):
    dates = AGES[window]
    refs = {t:readings(read_earth(t)) for t in dates}
    summary = {}
    for kind in CASES:
        folder = OUT/f'w{window}-{kind}'
        held = OUT/f'w{window}-held'
        with np.load(folder/f'{window}.npz') as test, np.load(held/f'{window}.npz') as ref:
            for k in FIELDS:
                np.testing.assert_array_equal(test[k],ref[k])
        log = {int(-r['t']):r for r in map(json.loads,(folder/'log.jsonl').read_text().splitlines())}
        if list(log) != list(range(window,dates[-1]-1,-1)):
            raise ValueError(f'Unfinished {folder}')
        data = {}
        for t in dates:
            with np.load(folder/f'{t}.npz') as test, np.load(held/f'{t}.npz') as ref:
                z, fixed = test['grid'], ref['grid']
            shared = (z>0)&(fixed>0)
            w = np.broadcast_to(weights(len(z)),z.shape)
            common = wmedian(z[shared],w[shared])-wmedian(fixed[shared],w[shared])
            data[t] = dict(**readings(z), common_delta=common,
                           common_area=100*w[shared].sum()/w.sum(), far=log[t]['far'],box=log[t]['box'])
        metrics = {mode:{k:float(np.mean([abs(data[t][mode][k]-refs[t][mode][k]) for t in dates]))
                         for k in METRICS} for mode in ('raw','marine')}
        far = {k:float(np.mean([d['far'][k] for d in data.values()])) for k in ('wet','deep')}
        common = float(np.mean([d['common_delta'] for d in data.values()]))
        peak = max(r['peak'] for r in log.values())
        minimum = min(r['minimum'] for r in log.values())
        summary[kind] = dict(peak=peak,minimum=minimum,errors=metrics,far=far,common_delta=common,
                             last_box=data[dates[-1]]['box'], data=data)
        print(kind, 'peak, min', round(peak),round(minimum,2), 'wet, deep, common, box',
              np.round([*far.values(),common,data[dates[-1]]['box']['wet']],2))
        for mode,r in metrics.items():
            print(mode,np.round(list(r.values()),2))
    keys = [k for k in CASES if k!='held']
    fixed = summary['held']
    count = dict(flood=sum(summary[k]['far']['wet']-fixed['far']['wet']>=3 for k in keys),
                 box=sum(summary[k]['last_box']['wet']>50 for k in keys))
    for mode in ('raw','marine'):
        count[mode] = sum(summary[k]['errors'][mode]['median_m']>=1.2*fixed['errors'][mode]['median_m'] for k in keys)
    print('counts',count)
    (OUT/f'result{window}.json').write_text(json.dumps(dict(count=count,arms=summary,earth=refs),
                                                      indent=2,allow_nan=False))


if __name__=='__main__':
    for w in map(int,sys.argv[1:] or AGES):
        measure(w)
