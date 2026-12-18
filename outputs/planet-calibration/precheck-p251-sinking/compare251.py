"""Regional density columns, common seismic operators and present-day gravity."""
import numpy as np
from run251 import OUT, R, mf, read, save
from compare249 import regions, load, references, compare, band, kernels, metrics, places, compare_depth
from profiles247 import MODELS, observed
from sector248 import grid

BINS = np.array([700.,1000.,1700.,2500.,2891.])
LON,LAT,XYZ = grid()


def columns(name,z,x,edges):
    # Integrate only the part of a layer in each depth interval. Remove the
    # spherical mean before clipping at each depth, with a common degree 31.
    edges = np.asarray(edges)
    assert len(edges)==len(z)+1 and (np.diff(edges)>0).all()
    weights = np.cos(np.radians(LAT))
    masks = dict(sector=np.ones_like(LON,bool),
                 interior=(LON>=-100)&(LON<-60)&(LAT>=25)&(LAT<50))
    cols = np.zeros((len(BINS)-1,*LON.shape))
    for i,(depth,v) in enumerate(zip(z,x,strict=True)):
        lo,hi = edges[i:i+2]
        if hi<=BINS[0]:
            continue
        split = (np.minimum(hi,BINS[1:])-np.maximum(lo,BINS[:-1])).clip(min=0)/(hi-lo)
        v = v.copy()
        v[0] = 0.
        a = mf.synthesis(v,31,XYZ.reshape(-1,3)).reshape(LON.shape)
        cols += split[:,None,None]*a.clip(min=0)*(1-depth*1000/R)**2
    for label,m in masks.items():
        means = cols[:,m]@weights[m]/weights[m].sum()
        for i,value in enumerate(means):
            yield dict(name=name,region=label,lo=BINS[i],hi=BINS[i+1],kg_m2=value,
                       fraction=value/means.sum(),total=means.sum())


def main():
    results,seismic,profiles,summary = [],[],[],[]
    refs = {(lo,hi):list(references(lo,hi)) for lo,hi in ((1000,1700),(1700,2500))}
    for model in MODELS:
        z,f,s = observed(model)
        profiles.extend(columns(model,z,f+s,np.r_[300.,(z[1:]+z[:-1])/2,2891.]))
    for path in sorted(OUT.glob('*/final.npz')):
        dest = path.parent
        code,mode,degree = dest.name.split('-')
        info = dict(code=code,mode=mode,degree=degree)
        v = load(dest)
        r,x = v['r'],v['x']
        a,h,s = v['y']
        d = compare_depth(s)[0]
        results.append(dict(**info,**metrics(a,h),**places(a),**regions(r,x),
                            cap_km=d['cap_km'],cap_corr=d['cap_corr']))
        z = (R-r[:-8])/1.e3
        profiles.extend(columns(dest.name,z,x[:-8],np.linspace(300.,2891.,len(z)+1)))
        k = kernels('sh08',tuple(r))[1]
        for (top,base),models in refs.items():
            field = band(k,x,top,base)
            for model,kind,o in models:
                for lo,hi in [(2,2),(4,4),(2,8)]:
                    seismic.append(dict(**info,top=top,model=model,kind=kind,lo=lo,hi=hi,**compare(field,o,lo,hi)))
        log = read(dest/'checks.csv')
        assert len(log)==250
        steps = read(dest/'steps.csv')
        last = steps[-1]
        total = float(last['admitted'])
        summary.append(dict(**info,**{k:last[k] for k in ('admitted','depth','lon','lat')},
                            **{k:float(last[k])*float(last['kg'])/total for k in ('upper','deep','basal')},
                            **{k:max(float(row[k]) for row in log) for k in ('thermal','tracer','volume')},
                            paid=log[-1]['paid'],area=log[-1]['area']))
    for key,table in [('results',results),('seismic',seismic),('profiles',profiles),('summary',summary)]:
        save(OUT/(key+'.csv'),table)


if __name__=='__main__':
    main()
