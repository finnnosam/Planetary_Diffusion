"""Pack the before/after maps, exact annual displacements, and the original event windows."""
import csv
import json
from pathlib import Path
import numpy as np

from compare230 import OUT, CACHE, AGES, data
from report228 import pack, SRC
from scripts.earth_history import COLORS, code


def main():
    a,tr,regions,earth = data()
    with np.load(SRC/'paired.npz') as p:
        ref = p['pos'][0][:,a['site']-1]
    paths = [ref]+[v['pos'][AGES] for v in tr.values()]
    frames = [pack(t,paths,a,cache=CACHE,band_codes=code) for t in AGES]
    with (OUT/'intervals.csv').open() as f:
        events = list(csv.DictReader(f))
    groups = {}
    with (OUT/'heights.csv').open() as f:
        heights = list(csv.DictReader(f))
    fixed = np.logical_and.reduce([v['key'][250]>=0 for v in tr.values()])
    for name,k in regions.items():
        use = k&fixed
        def mean(h):
            return np.round(np.average(h[:,use],axis=1,weights=a['area'][use]),2).tolist()
        level = [mean(v['ground']) for v in tr.values()]
        read = sorted([row for row in heights if row['region']==name and row['mode']=='raw'],
                      key=lambda r:int(r['age']))
        chart = [[float(r[s]) for r in read] for s in ('Earth','open','partial')]
        rows = [r for r in events if r['region']==name and r['kind'] in ('5 Myr','episode 25','1 Myr')]
        groups[name] = dict(ix=np.flatnonzero(k).tolist(),n=int(use.sum()),ground=level,relative=chart,events=rows)
    payload = dict(groups=groups,frames=frames,size=len(a['site']),palette=COLORS)
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(template.replace('__DATA__',json.dumps(payload,allow_nan=False,
                                            separators=(',',':'))),encoding='utf8')


if __name__=='__main__':
    main()
