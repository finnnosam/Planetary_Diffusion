"""Where did the material that survives in the deep tropical Atlantic enter?"""
import numpy as np
from run256 import OUT,CODES,save


def check(code):
    with np.load(OUT/f'{code}-control'/'origin.npz') as f:
        d = dict(f)
    x = d['cross']
    lon = np.degrees(np.arctan2(x[:,1],x[:,0]))
    lat = np.degrees(np.arcsin(np.clip(x[:,2],-1.,1.)))
    inside = (lon>=-60)&(lon<0)&(lat>=0)&(lat<30)
    n = 48
    delta = np.pi/n
    i = np.minimum((np.arccos(np.clip(x[:,2],-1.,1.))/delta).astype(int),n-1)
    j = np.floor(np.arctan2(x[:,1],x[:,0])/delta+.5).astype(int)%(2*n)
    # Minimum whole-cell hops to ANY cell in the target. A corner hop
    # costs one, including across the longitude seam.
    di = np.maximum(0,np.maximum(16-i,i-23))
    dj = np.minimum(np.maximum(0,80-j),j+1)
    hops = np.maximum(di,dj)
    pair = (d['donor']==902)&(d['host']==101)&(d['enter']>=0)
    for a,b in [(0,251)]+[(a,a+25) for a in range(0,250,25)]:
        use = pair&(d['burial']>=a)&(d['burial']<b)
        for label,w in [('all',d['mass']),('survivors',d['ans'][:,1])]:
            total = w[use].sum()
            if total<=0:
                continue
            def share(mask):
                return w[use&mask].sum()/total
            yield dict(code=code,lo=a,hi=b,group=label,kg=total,outside=share(~inside),
                       outside_grid=share(hops>=1),two_plus=share(hops>=2),three_plus=share(hops>=3),
                       west=share((lon<-60)&(lon>=-180)))


if __name__=='__main__':
    save(OUT/'inflow.csv',[r for code in CODES for r in check(code)])
