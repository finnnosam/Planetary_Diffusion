"""Can the upper plate carry the trench? Compare reconstructed geometries directly."""
import numpy as np
from path250 import (BEFORE, OUT, Path, KM, PAIRS, MODES, HISTORIES, select, geometry, load, save, DIP)
from match244 import E3


def boxes(d):
    x,y,z = d['pos'].T
    lon = np.degrees(np.arctan2(y,x))
    lat = np.degrees(np.arcsin(z))
    sector = select(d,PAIRS[0])&(d['burial']==80)&(lon>=-110)&(lon<=-75)
    for label,lo,hi in [('south',25,34.3),('central',34.3,46.7),('north',46.7,55)]:
        yield label,sector&(lat>=lo)&(lat<hi)


def complete():
    fields = {}
    for path in [E3/'trenches.npz',BEFORE/'supplement.npz']:
        with np.load(path) as a:
            take = (a['conv_mm_yr']>0)&(a['t']<=124)
            for key in ('sub_pid','over_pid','t','xyz','n_over','length_km','conv_mm_yr'):
                fields.setdefault(key,[]).append(a[key][take])
    a = {k:np.concatenate(v) for k,v in fields.items()}
    d = dict(pos=a['xyz'],direction=a['n_over'],speed=a['conv_mm_yr']/1000,host=a['over_pid'],
             donor=a['sub_pid'],burial=a['t'],mass=a['length_km'],cross=a['xyz'])
    angle = 660/np.tan(DIP)/KM
    d.update(area=d['mass']*a['conv_mm_yr']*1.e6,age=np.full(len(d['mass']),np.nan),
             cross=np.cos(angle)*d['pos']+np.sin(angle)*d['direction'])
    return d


def carry():
    d = complete()
    groups = [(label,m,PAIRS[0],(5,10,15)) for label,m in boxes(d)]
    for label,pair,first,last in [('Farallon',PAIRS[0],100,124),('Izanagi',PAIRS[1],100,124),
                                  ('Nazca',(911,201),5,12),('Cocos',(909,224),5,12)]:
        groups.append((label,select(d,pair)&(d['burial']>=first)&(d['burial']<=last),pair,(5,)))
    for label,m,pair,steps in groups:
        u = {k:v[m] for k,v in d.items()}
        e = Path('ref','moving',u,np.zeros(m.sum(),bool))
        for dt in steps:
            t = u['burial']-dt
            moved = e.move(u['pos'],slice(None),t)
            distances = np.full((2,len(t)),np.nan)
            for age in np.unique(t):
                j = t==age
                ref = d['pos'][select(d,pair)&(d['burial']==age)]
                if len(ref):
                    for dst,pos in zip(distances,[u['pos'],moved]):
                        dst[j] = KM*np.arccos((pos[j]@ref.T).max(1).clip(-1,1))
            valid = np.isfinite(distances).all(0)
            w = u['mass'][valid]
            fixed,motion = distances[:,valid]
            yield dict(section=label,dt=dt,n=len(w),coverage=w.sum()/u['mass'].sum(),
                       fixed=np.average(fixed,weights=w),host=np.average(motion,weights=w),
                       closer=np.average(motion<fixed,weights=w))


def crossing():
    for name in (*HISTORIES,'geometry'):
        d = load(name) if name!='geometry' else complete()
        if name=='geometry':
            j = select(d,PAIRS[0])&(d['burial']==80)
            d = {k:v[j] for k,v in d.items()}
        under,_ = geometry(d)
        for mode in MODES:
            e = Path(name,mode,d,under)
            for label,j in boxes(d):
                take = j&(e.when>=0)
                if not take.any():
                    continue
                p = d['pos'][take]
                east = np.cross([0.,0.,1.],p)
                east /= np.linalg.norm(east,axis=1)[:,None]
                north = np.cross(p,east)
                dx = (e.cross[take]-p)*KM
                def mean(v):
                    return np.average(v,weights=d['area'][take])
                yield dict(source=name,mode=mode,section=label,n=take.sum(),fraction=mean(under[take]),
                           arrived=d['area'][take].sum()/d['area'][j].sum(),
                           speed=mean(e.v[take]),floor=mean(d['age'][take]) if name!='geometry' else None,delay=mean(80-e.when[take]),
                           east=mean((dx*east).sum(1)),north=mean((dx*north).sum(1)),
                           inward=mean((dx*d['direction'][take]).sum(1)))


if __name__=='__main__':
    save(OUT/'frame.csv',list(carry()))
    save(OUT/'crossing.csv',list(crossing()))
