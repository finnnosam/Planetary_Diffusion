"""Produce a standalone, scrubbable regional height record."""
import csv
import json
from pathlib import Path

import numpy as np
from events224 import NAMES, OUT, series, read, interesting, interval


def build():
    a,x = series()
    c = read('response')['continuous']
    events = interesting(a,x)
    data = []
    with (OUT/'examples.csv').open() as f:
        examples = list(csv.DictReader(f))
    for n,name in enumerate(NAMES):
        m = a['region']==n
        w = a['area'][m]
        def curve(arr):
            return np.average(arr[:,m],axis=1,weights=w).round(2).tolist()
        record = dict(name=name.replace('Parana','Paraná'),count=int(m.sum()),ground=curve(x['ground']),
                      sea=curve(x['sea']),continuous=curve(c),clean=curve(x['no_slab']),
                      flood=curve(100*(x['z']<=0)),intervals=[])
        for i,o,y in events:
            if i==n:
                result = interval(a,x,n,o,y)
                record['intervals'].append([o,y,round(result['falling'],1)])
        if n<3:
            site,age = [(15144,5),(12703,21),(15369,21)][n]
            e = next(r for r in examples if int(r['site'])==site and int(r['younger'])==age)
            record['example'] = [site,age,round(float(e['ground_change'])),round(float(e['old_mask_change']))]
        data.append(record)
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('/*DATA*/',json.dumps(data,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    build()
