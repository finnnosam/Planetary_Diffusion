"""Read collision delivery near the extreme nodes. Spatial totals, not a material lineage."""
import json
import numpy as np
from masks import CubeSphere, OUT, START


def measure(g,name):
    folder = OUT/'extension'/name
    records = [json.loads(line) for line in (folder/'log.jsonl').read_text().splitlines()]
    with np.load(START/'control/initial.npz') as f:
        ids = f['ids']
    result = {}
    for r in records:
        if r['peak'] <= 8850:
            continue
        age = int(-r['t'])
        data = dict(np.load(folder/f'peak{age}.npz'))
        i = data['z'].argmax()
        assert data['z'][i] == r['peak']
        node, src = int(data['loc'][i]), int(data['src'][i])
        x,y,z = g.xyz[node]
        old = data['old'][i]
        pid = int(data['pid'][i])
        row = result[age] = dict(node=node, peak=r['peak'], src=src, continuous=bool(data['keep'][i]),
                               start_id=int(ids[pid]) if pid < len(ids) else None, pid=pid,
                               old_age=float(old) if np.isfinite(old) else None,
                               thick=float(data['thick'][i]), pre=float(data['pre'][i]),
                               lat=np.degrees(np.arcsin(z)),lon=np.degrees(np.arctan2(y,x)))
        totals = []
        for a in (age+2,age+1,age):
            with np.load(folder/f'peak{a}.npz') as f:
                j = f['loc']
                select = g.xyz[j]@g.xyz[node] >= np.cos(100e3/g.radius)
                totals.append((g.area[j[select]]@f['incoming'][select])/1e9)
        row['within100_km3'] = totals
        print(name,age,node,src,row['continuous'],row['start_id'],row['old_age'],
              *np.round([row[k] for k in ('lat','lon','thick','pre')]+totals,1))
    return result


if __name__ == '__main__':
    g = CubeSphere(217)
    data = {name:measure(g,name) for name in ('full-slabs','forward-slabs')}
    (OUT/'peaks.json').write_text(json.dumps(data,indent=2,allow_nan=False))
