"""Pack an offline timeline with all one-degree land seeds."""
import base64
import csv
import json
from pathlib import Path
import zlib

import numpy as np

from collect import OUT
from reference import AGES, seeds
from measure import load, regions
from scripts.earth_history import code, COLORS


def data(name):
    def parse(x):
        try:
            return float(x) if x and x!='nan' else None
        except ValueError:
            return x
    with (OUT/(name+'.csv')).open() as f:
        return [{k:parse(v) for k,v in r.items()} for r in csv.DictReader(f)]


def pack(a):
    return base64.b64encode(zlib.compress(a.tobytes(),4)).decode('ascii')


def coords(v):
    x,y,z = v.transpose(2,0,1)
    return [np.degrees(np.arctan2(y,x))*100, np.degrees(np.arcsin(z.clip(-1,1)))*100]


def build():
    tr,topo,d = map(load,['tracks','topology','fields'])
    cells,_ = seeds()
    masks = regions(cells)
    bits = sum(m.astype(int)<<j for j,m in enumerate(masks.values()))
    flags = tr['hidden'].astype(int)+2*tr['surface']+4*topo['deform']
    for i in AGES[1:]:
        flags[i] += 8*tr['moved'][i-5:i].any(axis=0)
    fields = [*coords(d['world']),*coords(topo['xyz'][AGES]),*coords(tr['virtual'][AGES]),
              *coords(tr['pos'][AGES]),*d['z'][0],tr['host'][AGES],flags[AGES]]
    a = np.stack(fields,axis=-1)
    host = a[:,:,10]
    assert host.min() >= -1 and host.max() < 65535 and not (host==32768).any()
    host[host>32767] -= 65536
    assert np.nanmax(np.abs(a))<32768
    payload = dict(cells=cells.tolist(),bits=bits.tolist(),regions=list(masks),colors=COLORS,
                   points=pack(np.nan_to_num(a.round(),nan=-32768).astype('<i2')),
                   maps=pack(code(d['frames']).astype('u1')),
                   motion=[r for r in data('motion') if r['age']%5==0],
                   events=[r for r in data('events') if r['older']-r['younger']==5],
                   **{k:data(k) for k in ['moving','sea','globe','duration','present']})
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    html = template.replace('/*PAYLOAD*/',json.dumps(payload,separators=(',',':'),allow_nan=False))
    (OUT/'index.html').write_text(html,encoding='utf8')


if __name__=='__main__':
    build()
