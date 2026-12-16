"""Pack common sites as centidegrees, with exact source metrics in a companion table."""
from pathlib import Path
import base64
import csv
import json

import numpy as np

from compare import OUT, AGES, load, grid, selections, save, distance, categories, LAND, MOUNTAIN, SEA, ICE


def build():
    d = load('paired',OUT)
    cells, dates, flags, pos, z = (d[k] for k in ('cells','dates','flags','pos','z'))
    w = grid(180).area[cells]/1e6
    masks = selections(cells)
    groups = sum(m.astype(int)<<i for i,m in enumerate(masks.values()))
    stats, audit = [], []
    frames = []
    for i,t in enumerate(AGES):
        gaps = distance(pos[:3,i],pos[3,i])
        good = np.all(np.isfinite(gaps[[0,2]]),axis=0)
        all_pairs = good.copy()
        if t:
            good &= np.isfinite(gaps[1])
        for name,m in masks.items():
            active = good & m
            row = dict(region=name,age=t,sites=active.sum(),coverage=100*w[active].sum()/w[m].sum())
            for key,g in zip(['atlas','matthews','muller'],gaps):
                row[key+'_km'] = np.average(g[active],weights=w[active]) if active.any() else np.nan
            # Account for the high-error sites dropped by requiring a third source.
            for label,mask in [('original',m & all_pairs), ('excluded', m & all_pairs & ~good)]:
                row[label+'_sites'] = int(mask.sum())
                row[label+'_coverage'] = 100*w[mask].sum()/w[m].sum()
                row[label+'_muller_km'] = np.average(gaps[2,mask],weights=w[mask]) if mask.any() else None
            audit.append([row['original_sites'],row['original_coverage'],row['original_muller_km'],
                          row['excluded_sites'],row['excluded_muller_km']])
            stats.append(row)
        # Motion-only points need no terrain value. Surface comparisons require both heights.
        valid = np.isfinite(z[:,:,i]).all((0,1))
        f = flags[i]
        state = ((f & SEA != 0) & (f & (LAND|MOUNTAIN)==0)).astype(int)
        state |= (categories(f)<0).astype(int)<<1
        state |= ((f & ICE!=0) | (f==0)).astype(int)<<2
        state |= (~valid).astype(int)<<3
        for bit,a in enumerate(z[:,:,i].reshape(4,-1),4):
            state |= (a<=0).astype(int)<<bit
        x,y,h = np.moveaxis(pos[:,i,good],-1,0)
        lon = np.degrees(np.arctan2(y,x))
        lat = np.degrees(np.arcsin(h.clip(-1,1)))
        coords = np.column_stack([lon.T,lat.T])
        raw = np.column_stack((cells[good]-32768,groups[good],state[good],
                               np.rint(100*np.nan_to_num(coords)))).astype('<i2')
        frames.append(base64.b64encode(raw.tobytes()).decode())
    save(OUT/'motion.csv',stats)
    args = dict(frames=frames,dates=dates.tolist(),names=list(masks),audit=audit,areas=[w[m].sum() for m in masks.values()],
                bands=(grid(180).area.reshape(180,360)[:,0]/1e6).tolist())
    with (OUT/'intervals.csv').open() as f:
        args['intervals'] = [r for r in csv.DictReader(f) if r['scale']=='original']
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('/*DATA*/',json.dumps(args,separators=(',',':'))),encoding='utf8')


if __name__ == '__main__':
    build()
