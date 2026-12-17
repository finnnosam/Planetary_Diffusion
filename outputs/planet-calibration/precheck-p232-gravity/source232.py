"""Which parts of the synthetic force field differ from fast tomography?"""
import numpy as np

from budget232 import earth, L, R, OUT, DEPTHS, save, prod, rms, kernels, metrics, sources, compare_depth


def responses(r,x):
    open_k,partial = kernels(tuple(r))
    h = open_k.KH[L].T*x/3300
    n = open_k.geoid_kernels()[0][L].T*x
    s = partial.interface_load[L].T*x
    z = (R-r)/1000
    v = np.stack((n,h,s),axis=1)
    result = {tag:v[(z>=lo)&(z<hi)].sum(0) for tag,lo,hi in DEPTHS}
    np.testing.assert_allclose(result['all'],sum(list(result.values())[1:]),atol=1e-7)
    return result


def tomography(name,fast):
    _,ls = earth.density_loads(name,fast,300.)
    return responses(R-np.array([z for z,_ in ls])*1000,np.stack([v for _,v in ls]))


def main():
    synthetic = {name:responses(r,x) for name,r,x in sources() if name in ('E3 thermodynamic','adopted')}
    rows,contrasts = [],[]
    for model in ('smean2','s40rts'):
        full = tomography(model,False)
        fast = tomography(model,True)
        slow = full['all']-fast['all']
        for name,case in synthetic.items():
            original = case['all']
            tests = {'synthetic':original,'fast':fast['all'],'full':full['all'],'plus slow':original+slow}
            for tag in case:
                if tag != 'all':
                    tests[tag] = original-case[tag]+fast[tag]
                for kind,i,lo,hi in [('relief',1,1,31),('geoid',0,2,8),('sheet',2,1,31)]:
                    u,v = case[tag][i],fast[tag][i]
                    a,b = rms(u,lo,hi),rms(v,lo,hi)
                    contrasts.append(dict(source=name,model=model,depth=tag,field=kind,
                                          synthetic=a,fast=b,ratio=a/b,corr=prod(u,v,lo,hi)/(a*b)))
            for test,(n,h,s) in tests.items():
                stats,_ = compare_depth(s)
                rows.append(dict(source=name,model=model,case=test,**metrics(n,h),**stats))
    save(OUT/'sources.csv',rows)
    save(OUT/'contrast.csv',contrasts)


if __name__ == '__main__':
    main()
