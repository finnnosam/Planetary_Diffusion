"""Offline maps of coupled relief and measured changes in the five lowlands."""
import base64
import csv
import json
from pathlib import Path
import numpy as np
from run233 import OUT, mf
from compare233 import ARMS, kernels, rms, responses
from sites229 import NAMES


def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def main():
    lat,lon = np.deg2rad(np.mgrid[89.5:-90:-1,-179.5:180:1].reshape(2,-1))
    xyz = np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],1)
    heights = {(r['arm'],int(r['age']),r['region']):float(r['ground'])
               for r in read('heights') if r['cohort']=='common'}
    scores = {r['arm']:[round(float(r[k+'_VR']),3) for k in ('chambat','nakiboglu')]
              for r in read('gravity') if r['interface']=='partial'}
    def field(h):
        v = np.rint(mf.synthesis(h,31,xyz)/5).clip(-127,127).astype('i1')
        return [round(rms(h,1,31),1),base64.b64encode(v).decode('ascii')]
    frames = []
    for t in range(85,-1,-5):
        frame = []
        for arm in ARMS:
            with np.load(OUT/arm/f'{t:03}.npz') as d:
                r,x = d['radii'],d['loads']
            h = kernels(tuple(r))[1].surface(x)[0]/3300
            mid = responses(r,x)['middle'][1]
            if arm=='control':
                reference = h
            frame.append(dict(maps=[field(h),field(mid),field(h-reference)],long=round(rms(h,1,3),1),
                              heights=[heights[arm,t,name] for name in NAMES]))
        frames.append(frame)
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    data = dict(frames=frames,scores=[scores[a] for a in ARMS])
    (OUT/'index.html').write_text(template.replace('@@DATA@@',json.dumps(data,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    main()
