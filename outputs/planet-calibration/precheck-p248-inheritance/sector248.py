"""Compare dated cohorts, reconstructions and present fast anomalies in the same sector."""
import numpy as np
from groups248 import dataset,groupinfo,centroid,scores
from compare248 import references,load
from replay248 import OUT,SOURCES,MODELS,mf,R,path,save,data,observed
from match244 import nearest,select,PAIRS


def corridor():
    earth = data('earth')
    refs = list(references())
    rows = []
    for name in SOURCES:
        d = dataset(name,'empty')
        vals = scores(d,refs)
        for pair in PAIRS:
            take = select(d,pair)
            idx,km = nearest(d,earth,d['burial'],select(earth,pair))
            e = idx.clip(min=0)
            angle = np.degrees(np.arccos(np.einsum('ij,ij->i',d['direction'],earth['direction'][e]).clip(-1,1)))
            for lo in (75,100,125):
                a = take&(d['burial']>=lo)&(d['burial']<lo+25)
                if not a.any():
                    continue
                j = np.flatnonzero(a&(km<=150))
                if not len(j):
                    continue
                def mean(x):
                    return np.average(x[j],weights=d['area'][j])
                rows.append(dict(source=name,down=pair[0],over=pair[1],lo=lo,
                    covered=d['mass'][j].sum()/d['mass'][a].sum(),area=d['area'][j].sum()/1e6,
                    km=mean(km),normal=mean(angle),floor=mean(d['age']),same_floor=mean(earth['age'][e]),
                    speed_mm=mean(d['speed'])*1e3,same_speed=mean(earth['speed'][e])*1e3,**groupinfo(d,j,vals)))
    save(OUT/'corridors.csv',rows)


def grid():
    lon,lat = np.meshgrid(np.arange(-119.5,-20,1),np.arange(15.5,55,1))
    p,t = np.radians(lon),np.radians(lat)
    return lon,lat,np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=2)


def image(z,x,xyz):
    # Column mass per surface area of the positive part at each depth,
    # with the radial area factor. Both fields truncated at degree 31.
    out = np.zeros(xyz.shape[:2])
    for depth,a in zip(z,x):
        if 1700<=depth<2500:
            a = a.copy()
            a[0] = 0.
            v = mf.synthesis(a,31,xyz.reshape(-1,3)).reshape(out.shape)
            out += np.maximum(v,0)*(1-depth*1000/R)**2
    return out


def maps():
    lon,lat,xyz = grid()
    w = np.cos(np.radians(lat))
    fields,rows = {},[]
    for model in MODELS:
        z,f,s = observed(model)
        fields[model] = image(z,f+s,xyz)
    for name in SOURCES:
        for case in ('empty','aligned'):
            f = load(path(name,case))
            fields[name+'_'+case] = image((R-f['r'])/1.e3,f['x'],xyz)
    for name,a in fields.items():
        p,t = centroid((xyz*(a*w)[:,:,None]).sum((0,1)))
        def center(x):
            return x-np.average(x,weights=w)
        row = dict(name=name,lon=p,lat=t,mean=np.average(a,weights=w),west_share=(a*w)[lon<-70].sum()/(a*w).sum())
        for model in MODELS:
            x,y = center(a),center(fields[model])
            row[model] = (x*y*w).sum()/np.sqrt((x*x*w).sum()*(y*y*w).sum())
        rows.append(row)
    save(OUT/'sector.csv',rows)
    np.savez(OUT/'sector.npz',**fields)


if __name__=='__main__':
    corridor()
    maps()
