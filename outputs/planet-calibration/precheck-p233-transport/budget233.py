"""Signed change in present-day geoid skill by depth and harmonic degree."""
import numpy as np
from run233 import OUT,save
from compare233 import ARMS
from budget232 import kernels,geoids,prod,rms,DEPTHS,R,L


def loads(arm,t=0):
    with np.load(OUT/arm/f'{t:03}.npz') as d:
        return d['radii'],d['loads']


def main():
    for t in [80,75]:
        def response(arm):
            r,x = loads(arm,t)
            return kernels(tuple(r))[1].surface(x)[0]/3300
        f,d,c = map(response,['fine','drift','control'])
        print('At',t,'Ma, refined minus original, refined minus control, original minus control (m RMS)',
              rms(f-d,1,31),rms(f-c,1,31),rms(d-c,1,31))
    r,x = loads('control')
    k = kernels(tuple(r))[1]
    K = k.geoid_kernels()[0][L].T
    z = (R-r)/1000
    n0 = k.geoid(x)
    out = []
    for arm in ARMS[1:]:
        r1,y = loads(arm)
        np.testing.assert_array_equal(r1,r)
        n = k.geoid(y)
        for model,o in geoids():
            total = 0.
            for depth,lo,hi in DEPTHS[1:]:
                delta = (K*(y-x))[(z>=lo)&(z<hi)].sum(0)
                for l in range(2,9):
                    contribution = -prod(delta,n+n0-2*o,l,l)/prod(o,o)
                    total += contribution
                    out.append(dict(arm=arm,model=model,depth=depth,degree=l,change=contribution))
            np.testing.assert_allclose(total,(prod(n0-o,n0-o)-prod(n-o,n-o))/prod(o,o))
    save(OUT/'gravity-change.csv',out)


if __name__=='__main__':
    main()
