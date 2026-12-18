"""Cross two inventories with two spatial patterns at each fixed load radius."""
import numpy as np
from flow245 import OUT, PARTIAL, data, deposit, R, RADII, save, rms, prod, metrics
from budget244 import OBS, gradients


def main():
    rows,tests = [],[]
    z = (R-RADII)/1e3
    for name in ('continuity','earth','local'):
        a = deposit(data(name))[0]
        with np.load(OUT/f'{name}-volumepartial-48-1-1-8.npz') as f:
            b = f['x']
        # The degree-zero coefficient is proportional to inventory at this radius.
        assert (a[:,0].real>0).all() and (b[:,0].real>0).all()
        v = (b[:,:1]/a[:,:1]).real
        cases = dict(original=a,inventory=a*v,pattern=b/v,flow=b)
        out = {}
        for mode,x in cases.items():
            n,h = PARTIAL.geoid(x),PARTIAL.surface(x)[0]/3300
            out[mode] = n,h
            tests.append(dict(source=name,mode=mode,**metrics(n,h)))
        n0,h0 = out['original']
        n1,h1 = out['flow']
        for obs,o in OBS.items():
            total = power = 0.
            for factor,paths in [('inventory',[('original','inventory'),('pattern','flow')]),
                                 ('pattern',[('original','pattern'),('inventory','flow')])]:
                for lo,hi in [(300,1000),(1000,1700),(1700,2500),(2500,2850)]:
                    change = deg2 = deg4 = relief = 0.
                    for u,v in paths:
                        dx = (cases[v]-cases[u])*((z>=lo)&(z<hi))[:,None]
                        dn = PARTIAL.geoid(dx)
                        g = gradients(out[u][0],out[v][0])[obs]
                        change += .5*prod(dn,g)
                        deg2 += .5*prod(dn,g,2,2)
                        deg4 += .5*prod(dn,g,4,4)
                        relief += .5*prod(PARTIAL.surface(dx)[0]/3300,out[u][1]+out[v][1],1,31)
                    total += change
                    power += relief
                    rows.append(dict(source=name,obs=obs,factor=factor,lo=lo,hi=hi,
                                     VR=change,deg2=deg2,deg4=deg4,relief_power=relief))
            np.testing.assert_allclose(total,(rms(n0-o)**2-rms(n1-o)**2)/rms(o)**2,atol=1.e-9)
            np.testing.assert_allclose(power,rms(h1,1,31)**2-rms(h0,1,31)**2,atol=1.e-6)
    save(OUT/'source-split.csv',rows)
    save(OUT/'crossed.csv',tests)


if __name__=='__main__':
    main()
