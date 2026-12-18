"""Measure the younger source contributions at common observation bandwidths."""
import numpy as np
from region255 import R,OUT,CODES,KEYS,folder,save,B,mf,MODELS,observed,image,center,distance


def measure(degree):
    def low(z,x):
        return image(z,np.where(mf.alm_l(31)<=degree,x,0j))
    refs = {}
    for model in MODELS:
        z,x,y = observed(model)
        refs[model] = center(low(z,x+y))
    for code in CODES:
        for key in KEYS:
            p = folder(code,key,48,1,24)
            with np.load(p/'final.npz') as f:
                z = (R-f['r'][:-8])/1000
                full = low(z,f['x'][:-8])
            with np.load(p/'young.npz') as f:
                parts = {k:low(z,f[k]) for k in f.files}
            parts['under100'] = parts['0_74']+parts['75_99']
            net = center(full)
            sub = z[(z>=1700)&(z<2500)]
            for group,x in parts.items():
                rest = center(full-x)
                row = dict(name=p.name,group=group,degree=degree,lon=net[0],lat=net[1],
                           east=rest[0]-net[0],north=rest[1]-net[1])
                support = (full>0)*np.cos(B)
                for label,j in [('upper',sub<2100),('lower',sub>=2100),('both',sub>=1700)]:
                    row[label] = (x[j]*support[j]).sum()/(full[j]*support[j]).sum()
                for model,ref in refs.items():
                    row[model] = distance(rest,ref)-distance(net,ref)
                yield row


if __name__=='__main__':
    save(OUT/'bands.csv',[r for l in (8,12,16,24,31) for r in measure(l)])
