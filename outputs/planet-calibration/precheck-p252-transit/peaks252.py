"""Locate extreme temperatures before using a gridded slab inventory as a thermometer."""
import numpy as np
from boundary252 import OUT, Thermal, R, save
from phase252 import Phase, PER_K
from run251 import Path
from path250 import load, data, nearest, select


def scan(g,code):
    d = load(code)
    ref = data('earth')
    e = Path(code,'both',d,np.zeros_like(d['mass'],bool))
    e.bins = g.bin(e.cross)
    phase = Phase(g,'phase')
    for t in range(250,0,-1):
        j = (e.confirm>t)&(e.when<t)
        p,z = e.position(j,e.v[j]*(e.birth[j]-t),t)
        r = R-z*1.e3
        keep = (r>phase.lo)&(r<=phase.hi)
        for kind in ['pending','admitted']:
            if kind=='pending':
                idx = np.flatnonzero(j)[keep]
                bins = g.bin(p[keep])
                vol = phase.vol
            else:
                idx = np.flatnonzero((e.enter>=t-1)&(e.enter<t))
                bins = tuple(x[idx] for x in e.bins)
                vol = g.volume[g.layer]
            if not len(idx):
                continue
            mass = np.zeros(g.shape[1:])
            np.add.at(mass,bins,d['mass'][idx])
            cold = mass/vol/PER_K
            i,k = np.unravel_index(cold.argmax(),cold.shape)
            keys = idx[(bins[0]==i)&(bins[1]==k)]
            p = keys[np.argmax(d['mass'][keys])]
            match,km = nearest(dict(pos=d['pos'][[p]]),ref,d['burial'][[p]],
                               select(ref,(d['donor'][p],d['host'][p])))
            x,y,z0 = d['pos'][p]
            other = match[0]
            lon = (k*np.degrees(g.delta)+180)%360-180
            lat = 90-(i+.5)*np.degrees(g.delta)
            yield dict(code=code,t=t,kind=kind,lat=lat,lon=lon,count=len(keys),max_K=cold[i,k],
                       fill=d['area'][keys].sum()*95000/vol[i,0],donor=d['donor'][p],host=d['host'][p],
                       burial=d['burial'][p],speed=d['speed'][p]*1000,age=d['age'][p],
                       start_lat=np.degrees(np.arcsin(z0)),start_lon=np.degrees(np.arctan2(y,x)),
                       km=km[0],mapped_speed=ref['speed'][other]*1000 if other>=0 else np.nan,
                       mapped_age=ref['age'][other] if other>=0 else np.nan)


if __name__=='__main__':
    g = Thermal()
    save(OUT/'peaks.csv',[r for code in ('repaired','local') for r in scan(g,code)])
