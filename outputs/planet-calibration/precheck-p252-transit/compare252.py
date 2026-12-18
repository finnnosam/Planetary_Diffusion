"""Apply the same reference fields, radial windows and regional masks as pass 251."""
import numpy as np
from boundary252 import OUT, R, read, save
from compare251 import (columns, regions, load, references, compare, band, kernels, metrics,
                        places, compare_depth, MODELS, observed)


def main(root=OUT):
    results,seismic,profiles,summary = [],[],[],[]
    refs = {(lo,hi):list(references(lo,hi)) for lo,hi in ((1000,1700),(1700,2500))}
    for model in MODELS:
        z,f,s = observed(model)
        profiles.extend(columns(model,z,f+s,np.r_[300.,(z[1:]+z[:-1])/2,2891.]))
    for path in sorted(root.glob('*/final.npz')):
        dest = path.parent
        code,mode,degree,parts = dest.name.split('-')
        info = dict(name=dest.name,parts=parts,code=code,mode=mode,degree=degree)
        v = load(dest)
        r,x = v['r'],v['x']
        a,h,s = v['y']
        d = compare_depth(s)[0] if s.any() else dict(cap_km=0.,cap_corr=np.nan)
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
        save(root/(key+'.csv'),table)


if __name__=='__main__':
    main()
