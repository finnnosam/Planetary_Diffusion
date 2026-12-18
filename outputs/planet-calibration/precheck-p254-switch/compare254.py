"""Repeat the common measurement operators and add the North Pacific basal comparison."""
import numpy as np
from run254 import OUT, R, read, save, mf, LAW
from compare252 import main as score
from compare251 import metrics, places, compare_depth, references, band, compare, kernels, MODELS, observed
from groups248 import centroid

LON,LAT = np.meshgrid(np.arange(120.5,220),np.arange(30.5,75))
A,B = np.radians(LON),np.radians(LAT)
XYZ = np.stack([np.cos(B)*np.cos(A),np.cos(B)*np.sin(A),np.sin(B)],axis=-1)


def locations(name,z,x):
    for top,base in ((1700,2500),(2500,2892)):
        field = np.zeros_like(LON)
        for depth,v in zip(z,x,strict=True):
            if top<=depth<base:
                a = v.copy()
                a[0] = 0.
                u = mf.synthesis(a,31,XYZ.reshape(-1,3)).reshape(field.shape)
                field += u.clip(min=0)*(1-depth*1.e3/R)**2
        w = np.cos(B)*field
        lon,lat = centroid(np.einsum('ij,ijk->k',w,XYZ))
        yield dict(name=name,top=top,lon=lon%360,lat=lat,column=w.sum()/np.cos(B).sum())


def main():
    score(OUT)
    ref = list(references(2500,2892))
    maps,basal,stress = [],[],[]
    for model in MODELS:
        z,x,y = observed(model)
        maps.extend(locations(model,z,x+y))
    for path in sorted(OUT.glob('*/final.npz')):
        name = path.parent.name
        with np.load(path) as f:
            r,x = f['r'],f['x']
            maps.extend(locations(name,(R-r)/1.e3,x))
            k = kernels('sh08',tuple(r))[1]
            field = band(k,x,2500,2892)
            for model,kind,o in ref:
                for lo,hi in ((2,2),(4,4),(2,8)):
                    basal.append(dict(name=name,model=model,kind=kind,lo=lo,hi=hi,**compare(field,o,lo,hi)))
            for key in LAW:
                a,h,s = f[key]
                d = compare_depth(s)[0]
                stress.append(dict(name=name,law=key,**metrics(a,h),**places(a),
                                   cap_km=d['cap_km'],cap_corr=d['cap_corr']))
    for key,rows in [('regions',maps),('basal',basal),('stress',stress)]:
        save(OUT/(key+'.csv'),rows)


if __name__=='__main__':
    main()
