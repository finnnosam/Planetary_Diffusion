"""Assemble the offline comparison from compact common-grid maps and paired trajectories."""
import base64
import json
from pathlib import Path
import zlib
import numpy as np

from maps228 import OUT, AGES, CACHE
from measure228 import inputs, span, curves, SRC, ARMS


def encode(a):
    return base64.b64encode(zlib.compress(a.tobytes(),level=4)).decode('ascii')


def pixels(positions):
    """Quantize positions for the view only. Omit lost sites without changing indices."""
    x,y,z = positions.T
    xy = np.stack([180+np.degrees(np.arctan2(y,x)),90-np.degrees(np.arcsin(z.clip(-1,1)))],axis=1)
    return np.where(np.isfinite(xy),xy*10,-1).round().astype('<i2')


def pack(t,paths,a,*,cache=CACHE,band_codes=None):
    with np.load(cache/f'{t:03}.npz') as d:
        maps = np.vstack((d['earth_display'].reshape(1,-1),d['z'][0,1:]))
        # Preserve the side of zero after rounding for the palette.
        values = np.where(maps>0,np.maximum(1,np.rint(maps)),np.rint(maps))
        assert np.max(abs(values))<32767
        v = values.astype('<i2')
        pos = np.stack([pixels(p[t//5]) for p in paths])
        payload = np.concatenate([v.ravel(),pos.ravel()]).view('u1')
        if band_codes is not None:
            # Classify the original heights before rounding the hover values to metres.
            payload = np.concatenate([payload,band_codes(maps).astype('u1').ravel()])
        blob = encode(payload)
        return dict(blob=blob,area=[round(m['land_pct'],2) for m in json.loads(
                    (cache/f'{t:03}.json').read_text()) if m['grid']=='1deg' and m['mode']=='raw'],
                    sea=[round(float(s),2) for s in d['sea'][1:]])


def run():
    a,tracks,masks,earth = inputs()
    levels = curves()
    with np.load(SRC/'paired.npz') as p:
        reference = p['pos'][0][:,a['site']-1]
    paths = [reference]+[tr['pos'][AGES] for tr in tracks.values()]
    frames = [pack(t,paths,a) for t in AGES]
    motion = {}
    names = [*masks,'North minus South']
    fields = ['Miller','Haq','lagged','continuous','difference','sites','earth_relative',
              'lagged_map','continuous_map','lagged_median','continuous_median']
    for t in AGES:
        for old in AGES[AGES>t]:
            vals = span(tracks,earth,a['area'],masks,old,t,levels)
            assert [r['region'] for r in vals]==names
            motion[f'{old}-{t}'] = [[None if r.get(k) is None else round(float(r[k]),2)
                                     for k in fields] for r in vals]
    data = dict(frames=frames, motion=motion, names=names, region=a['region'].tolist())
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('__PAYLOAD__',json.dumps(data,separators=(',',':'),
                                       allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    run()
