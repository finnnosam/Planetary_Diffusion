"""Offline response explorer. Only gravity and relief are recomputed at fixed loads."""
import json
from pathlib import Path
import numpy as np
from budget232 import L, OUT, sources, kernels, geoids, prod, sites, compare_depth, rms


def main():
    results = {}
    for name,r,x in sources():
        a,b = kernels(tuple(r))
        h0,h1 = [k.surface(x)[0]/3300 for k in (a,b)]
        n0,n1 = [k.geoid(x) for k in (a,b)]
        stats,depth = compare_depth((b.interface_load[L].T*x).sum(0))
        def power(y,d,lo=2,hi=8):
            return np.array([prod(y,y,lo,hi),2*prod(y,d,lo,hi),prod(d,d,lo,hi)])
        curves = [power(h0,1.5*(h1-h0),1,31)]
        for _,obs in geoids():
            curves.append([1.,0.,0.]-power(n0-obs,1.5*(n1-n0))/prod(obs,obs))
        np.testing.assert_allclose(np.sqrt(curves[0]@[1.,2/3,4/9]),rms(h1,1,31))
        results[name] = dict(curves=np.array(curves).tolist(),std=stats['cap_km'],
                             corr=stats['cap_corr'],depth=(depth-depth.mean()).round(3).tolist())
    xyz,z = sites()
    lon = np.arctan2(xyz[:,1],xyz[:,0])
    lat = np.arcsin(xyz[:,2])
    t = lat.copy()
    for _ in range(12):
        t -= (2*t+np.sin(2*t)-np.pi*np.sin(lat))/(2+2*np.cos(2*t))
    coord = np.stack([lon*np.cos(t)/np.pi,np.sin(t)],axis=1)
    data = dict(cases=results,xy=coord.round(5).tolist(),depth=(z-z.mean()).round(3).tolist(),std=z.std())
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(template.replace('@@DATA@@',json.dumps(data,allow_nan=False)),encoding='utf8')


if __name__=='__main__':
    main()
