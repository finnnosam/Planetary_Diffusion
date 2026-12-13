"""Check the local delivery budget at the pass 181 ridge and summarize the crosses."""
import json
import numpy as np
from ridge import OUT, LAST, OLD, CROSS, CubeSphere


def record(name):
    rows = [json.loads(r) for r in (OUT/name/'run.jsonl').read_text().splitlines()]
    assert [r['t'] for r in rows] == list(range(-250,-209))
    return rows


def footprint(g):
    peak = json.loads((LAST/'peaks.json').read_text())['forward-slabs']['221']['node']
    return peak, g.xyz @ g.xyz[peak] >= np.cos(100e3/g.radius)


def delivered(name, near):
    result = []
    for age in (223,222,221):
        with np.load(OUT/name/f'input{age}.npz') as f:
            rows = f['rows']
        result.append(rows[near[rows[:,0].astype(int)]])
    return np.vstack(result)


def assess(name,g,peak,near):
    logs = record(name)
    apex = logs[29]
    dist = np.arccos(np.clip(g.xyz[apex['node']]@g.xyz[peak],-1,1))*g.radius/1e3
    with np.load(OUT/name/'z221.npz') as f:
        local = float(f['z'][near].max())
        assert f['z'].max() == apex['peak']
    rows = delivered(name,near)
    j,origin,receiver,received,site,donor,sent,source,v = rows.T
    incoming = v.sum()
    direct = (receiver==505)&(received==2)&(donor>0)&(donor!=505)&(sent==2)
    types = {(int(a),int(b),int(c),int(d)) for a,b,c,d in rows[:,[2,3,5,6]]}
    groups = []
    for a,b,c,d in sorted(types):
        use = (receiver==a)&(received==b)&(donor==c)&(sent==d)
        groups.append(dict(receiver=a,received=b,donor=c,sent=d,km3=v[use].sum()))
    groups.sort(key=lambda r:-r['km3'])
    np.testing.assert_allclose(sum(r['km3'] for r in groups),incoming,rtol=1e-8)
    if name == 'forward':
        trace = json.loads((LAST/'peaks.json').read_text())['forward-slabs']['221']
        np.testing.assert_allclose(incoming,sum(trace['within100_km3']),rtol=1e-6)
    result = dict(peak=apex['peak'],local=local,distance=dist,maximum=max(r['peak'] for r in logs),
                  high_dates=[int(-r['t']) for r in logs if r['peak']>8850],
                  minimum=min(r['minimum'] for r in logs),water=max(abs(r['water']-1.335e9) for r in logs),
                  area_km2=logs[0]['continent']*g.area.sum()/1e6,
                  total=incoming,direct=v[direct].sum(),original=v[sent==1].sum(),
                  added=v[sent==2].sum(),unknown=v[sent==0].sum())
    print(name,result)
    print(groups[:5])
    return dict(**result,groups=groups)


if __name__ == '__main__':
    g = CubeSphere(217)
    peak,near = footprint(g)
    results = {n:assess(n,g,peak,near) for n in (*OLD,*CROSS)}
    (OUT/'delivery.json').write_text(json.dumps(results,indent=2,allow_nan=False))
