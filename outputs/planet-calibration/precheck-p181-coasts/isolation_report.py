"""Read paired plate-505 checks and the corresponding two controls."""
import json
import numpy as np
from masks import OUT, START, CubeSphere, read_earth
from scripts.earth_start import comparison
from score import files, metrics


def main():
    g = CubeSphere(217)
    root = OUT/'extension'
    ref = json.loads((OUT/'resolution.json').read_text())
    peaks = json.loads((OUT/'peaks.json').read_text())
    with np.load(START/'control/initial.npz') as data:
        a = data['ages']
        on = data['ids'][data['owner']] == 505
    c = on & np.isnan(a)
    with np.load(OUT/'forward/initial.npz') as data:
        new = on & ~c & np.isnan(data['ages'])
    print('505 original and added km²',g.area[c].sum()/1e6,g.area[new].sum()/1e6,
          'original ocean age quartiles',np.percentile(a[new],[0,25,50,75,100]))
    for case in peaks.values():
        src = case['221']['src']
        print('nearest original continent on 505, km',src,
              np.arccos((g.xyz[c]@g.xyz[src]).max())*g.radius/1e3)
    node = ref['forward-slabs']['221']['node']
    results = {}
    for name in ('original-slabs','only505-slabs','omit505-slabs','forward-slabs'):
        folder = root/name
        logs = {int(-r['t']):r for r in map(json.loads,(folder/'log.jsonl').read_text().splitlines())}
        assert list(logs) == list(range(250,209,-1))
        apex = logs[221]
        i = apex['node'] if 'node' in apex else ref[name]['221']['node']
        d = np.arccos(np.clip(g.xyz[i]@g.xyz[node],-1,1))*g.radius/1000
        result = results[name] = dict(distance_km=d, peak221_m=apex['peak'],
            peak_m=max(r['peak'] for r in logs.values()), minimum_m=min(r['minimum'] for r in logs.values()),
            water_error_km3=max(abs(r['water']-1.335e9) for r in logs.values()),
            flagged=[t for t,r in logs.items() if r['peak']>8850])
        print(name,result,flush=True)
        assert result['minimum_m']>0
        for age in (250,245,240,230,220,210):
            if age>=240 and name in ref:
                z = np.load(files(name,'prescribed')[1].with_suffix('.npy'))[250-age]
            else:
                z = np.load(folder/f'{age}.npy')
            result[age] = comparison(read_earth(age),z)
        for mode in ('raw','marine'):
            for ages in ((250,), (245,240), (230,220,210)):
                print(mode,ages,np.round(np.mean([metrics(result[t]['1'],mode) for t in ages],axis=0),2))
    (OUT/'isolation.json').write_text(json.dumps(results,indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
