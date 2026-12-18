"""Apply identical seismic, geoid, and regional tests to the full dynamic replays."""
import numpy as np
from run249 import OUT, R, save, read, kernels
from profiles247 import MODELS, metrics, places, compare_depth, observed
from compare248 import load, references, metrics as compare
from compare247 import band
from sector248 import grid, image, centroid


def regions(r,x):
    lon,lat,xyz = grid()
    p,t = np.meshgrid(np.radians(np.arange(85.5,155)),np.radians(np.arange(20.5,65)))
    east = np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=2)
    anom = image((R-r)/1e3,x,east)*np.cos(t)
    u,v = centroid((east*anom[:,:,None]).sum((0,1)))
    m = image((R-r)/1e3,x,xyz)*np.cos(np.radians(lat))
    a,b = centroid((xyz*m[:,:,None]).sum((0,1)))
    return dict(lon=a,lat=b,west=m[lon<-70].sum()/m.sum(),asia_lon=u,asia_lat=v)


def main():
    rows,seismic,drift,checks = [],[],[],[]
    maps = []
    for model in MODELS:
        z,fast,slow = observed(model)
        maps.append(dict(model=model,**regions(R-z*1000,fast+slow)))
    save(OUT/'regions.csv',maps)
    refs = list(references())
    for file in sorted(OUT.glob('*/final.npz')):
        dest = file.parent
        name,mode,n,refine,degree = dest.name.split('-')
        info = dict(source=name,mode=mode,n=n,refine=refine,degree=degree)
        v = load(dest)
        r,x = v['r'],v['x']
        a,h,s = v['y']
        d = compare_depth(s)[0] if s.any() else {}
        rows.append(dict(**info,**metrics(a,h),**places(a),**regions(r,x),
                         measured_km=d.get('measured_km'),cap_km=d.get('cap_km'),cap_corr=d.get('cap_corr')))
        # The common partial response measures the density difference in
        # isolation, regardless of the operator in the dynamic experiment.
        k = kernels('sh08',tuple(r))[1]
        field = band(k,x,1700,2500)
        for model,kind,o in refs:
            for lo,hi in [(2,2),(4,4),(2,8)]:
                seismic.append(dict(**info,model=model,kind=kind,lo=lo,hi=hi,**compare(field,o,lo,hi)))
        log = read(dest/'budget.csv')
        assert len(log)==250
        checks.append(dict(**info,**{k:max(float(row[k]) for row in log) for k in ('thermal','labels','volume')},
                           paid=log[-1]['paid'],export=log[-1]['export']))
        if (dest/'motion.csv').exists():
            for row in read(dest/'motion.csv'):
                drift.append(dict(**info,**row))
        elif (dest/'split.csv').exists():
            for row in read(dest/'split.csv'):
                if row['lo']=='100' and row['selection']=='matched':
                    drift.append(dict(**info,**{k:row[k] for k in ('pair','kg','km','admitted')},
                                      share=float(row['kg'])/float(row['admitted'])))
    for key,table in [('results',rows),('seismic',seismic),('motion',drift),('checks',checks)]:
        if table:
            save(OUT/(key+'.csv'),table)


if __name__=='__main__':
    main()
