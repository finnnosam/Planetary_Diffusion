"""Locate the inherited path's maximum and quantify its influence on the result."""
import json
import numpy as np

from scripts.earth_history import CubeSphere
from scripts.earth_motion import METRICS
from long import LONG, PAIR


def inspect():
    report = json.loads((LONG/'comparison/metrics.json').read_text())
    g = CubeSphere(217)
    peak = report['integrity']['inherited']['peak_m']
    with np.load(LONG/'inherited/050.npz') as d:
        i = d['elevation_m'].argmax()
        assert d['elevation_m'][i] == peak
    x, y, z = g.xyz[i]
    print(i, np.degrees(np.arcsin(z)), np.degrees(np.arctan2(y, x)))
    for name in PAIR:
        path = LONG/name
        rows = [json.loads(s) for s in (path/'history.jsonl').read_text().splitlines()]
        print(name, [(r['t'],r['peak']) for r in rows if abs(r['t']+50)<=1])
        with np.load(path/'050.npz') as d:
            for k in ('plate_id','continental','crust_thickness_m','sediment','dyn','elevation_m'):
                print(k, d[k][i], d[k][g.nbr[i]])
    for scale, terrain in report['terrain'].items():
        for kind, score in report['scores'][scale].items():
            dates = [str(t) for t in score['dates'] if t != 50]
            arr = np.array([[[m[kind][key] for key in METRICS] for m in terrain[t]] for t in dates])
            a, b = np.mean(abs(arr[:,1:]-arr[:,:1]),axis=0)
            print(scale, kind, a.round(2), b.round(2), 'passed',
                  all(b[:2] <= .8*a[:2]) and (b[2:]<a[2:]).sum() >= 2)


if __name__ == '__main__':
    inspect()
