"""Independent modern tests using USGS Slab2 and sampled oceanic trenches."""
import sys
from pathlib import Path as File
import numpy as np
from path250 import OUT, KM, Path, load, save, DIP, BEND, HISTORIES, MODES
sys.path.insert(0,str(File(__file__).resolve().parents[1]/'precheck-p188-depth'))
from depths import surface


def profile(reg,d,mask):
    j = mask&(d['burial']==0)
    a = np.arange(0,1001,5)[None,:,None]/KM
    xyz = np.cos(a)*d['pos'][j,None]+np.sin(a)*d['direction'][j,None]
    depth = surface(reg,xyz)[...,0]
    w = d['area'][j]
    for z in (75,125,200,300):
        hit = (depth[:,:-1]<z)&(depth[:,1:]>=z)
        use = np.flatnonzero(hit.any(1))
        i = hit[use].argmax(1)
        x,y = depth[use,i],depth[use,i+1]
        km = 5*(i+(z-x)/(y-x))
        def avg(v):
            return np.average(v,weights=w[use]) if len(use) else None
        for label,angle in [('original',DIP),('bend',BEND)]:
            dist = min(125,z)/np.tan(angle)+max(z-125,0)/np.tan(DIP)
            yield dict(region=reg,z=z,mode=label,n=len(use),coverage=w[use].sum()/w.sum(),
                       observed=avg(km),model=dist,mae=avg(abs(km-dist)))


def main():
    rows,profiles = [],[]
    for name in HISTORIES:
        d = load(name)
        for reg,donor in [('sam',911),('cam',909)]:
            j = d['donor']==donor
            if name=='repaired':
                profiles.extend(profile(reg,d,j))
            use = j&(d['burial']>0)&(d['burial']<=12)
            a = {k:v[use] for k,v in d.items()}
            length = a['speed']*1.e3*a['burial']
            base = length*np.sin(DIP)
            readings = []
            for mode in MODES[:4]:
                e = Path(name,mode,a,np.zeros(len(base),bool))
                p,z = e.position(slice(None),length,0.)
                obs = surface(reg,p)[:,0]
                readings.append((mode,z,obs))
            common = np.isfinite([q[2] for q in readings]).all(0)
            w = a['area']
            for lo,hi in [(0,125),(125,300),(300,660),(0,660)]:
                take = (base>=lo)&(base<hi)
                m = take&common
                for mode,z,obs in readings:
                    def avg(v):
                        return np.average(v[m],weights=w[m]) if m.any() else None
                    rows.append(dict(source=name,region=reg,mode=mode,lo=lo,hi=hi,n=m.sum(),
                                     mapped=w[take&np.isfinite(obs)].sum()/w[take].sum(),
                                     common=w[m].sum()/w[take].sum(),mae=avg(abs(z-obs)),bias=avg(z-obs)))
    save(OUT/'modern.csv',rows)
    save(OUT/'profiles.csv',profiles)


if __name__=='__main__':
    main()
