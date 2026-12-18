"""How much can a change of radial viscosity or transition resistance explain?"""
from functools import lru_cache
import numpy as np
from earth244 import OUT, fields, kernels, metrics, R, L, save, prod, rms, compare_depth, mf
from budget244 import available, OBS, gradients
from budget232 import sources, earth, DEPTHS, ETA
from tests232 import intervals


def layers(*rows):
    return (np.r_[mf.CMB_RADIUS_M/R,[1-z*1e3/R for z,_ in rows[1:]]],
            np.array([v*1e21 for _,v in rows]))


PROFILES = dict(sh08=ETA,R93=layers((2891,37),(670,1),(100,11)),
                LR98=layers((2891,50),(670,1),(130,10)),H84=layers((2891,30),(670,1)))


@lru_cache(None)
def pair(r,name):
    return tuple(mf.FlowKernels(R,r,*PROFILES[name],31,interface=i) for i in ('open','partial'))


def ceiling(n,dn,obs):
    error = 0.
    for l in range(2,9):
        p = prod(dn,dn,l,l)
        f = np.clip(prod(obs-n,dn,l,l)/p,0.,1.) if p else 0.
        error += prod(n+f*dn-obs,n+f*dn-obs,l,l)
    result = 1-error/prod(obs,obs)
    for v in (n,n+dn*2/3,n+dn):
        assert result >= 1-prod(obs-v,obs-v)/prod(obs,obs)-1.e-10
    return result


def bounds(cases):
    rows = []
    for model in PROFILES:
        for name,r,x in cases:
            a,b = pair(tuple(r),model)
            n,h = a.geoid(x),a.surface(x)[0]/3300
            u,v,s,_ = fields(b,x)
            v = v.sum(0)
            dn,dh = 1.5*(u-n),1.5*(v-h)
            values = {tag+'_bound':ceiling(n,dn,o) for tag,o in OBS.items()}
            rows.append(dict(model=model,run=name,**intervals(n,h,dn,dh),**values,
                             **metrics(u,v),**compare_depth(s)[0]))
    save(OUT/'limits.csv',rows)


def pieces(r,x):
    k = kernels(tuple(r))[1]
    n = k.geoid_kernels()[0][L].T*x
    h = k.KH[L].T*x/3300
    s = k.interface_load[L].T*x
    z = (R-r)/1000
    a = np.stack([n,h,s],axis=1)
    groups = {key:a[(z>=lo)&(z<hi)].sum(0) for key,lo,hi in DEPTHS}
    np.testing.assert_allclose(groups['all'],sum(list(groups.values())[1:]),atol=1.e-8)
    return groups


def density(cases):
    from compare233 import positive
    rows,ratios,deep = [],[],[]
    for model in ('smean2','s40rts'):
        _,ls = earth.density_loads(model,False,300.)
        radii = R-np.array([z for z,_ in ls])*1000
        loads = np.stack([v for _,v in ls])
        for mode,fn in [('signed',lambda y:y),('positive',positive)]:
            seism = pieces(radii,fn(loads))
            for name,r,x in cases:
                current = pieces(r,x)
                syn = pieces(r,fn(x)) if mode=='positive' else current
                for band,ref in seism.items():
                    # Replace one interval by the proxy response, keeping other layers untouched.
                    n,h,s = current['all']-current[band]+ref
                    info = dict(model=model,mode=mode,run=name,band=band)
                    rows.append(dict(**info,**metrics(n,h),**compare_depth(s)[0]))
                    if band=='deep' and mode=='signed':
                        a,b = current[band][0],ref[0]
                        before = current['all'][0]
                        for obs,g in gradients(before,n).items():
                            total = 0.
                            for l in range(2,9):
                                u,v = rms(a,l,l),rms(b,l,l)
                                magnitude = prod(.5*(v-u)*(a/u+b/v),g,l,l)
                                pattern = prod(.5*(v+u)*(b/v-a/u),g,l,l)
                                deep.append(dict(**info,obs=obs,degree=l,model_m=u,proxy_m=v,
                                                 magnitude=magnitude,pattern=pattern))
                                total += magnitude+pattern
                            np.testing.assert_allclose(total,prod(n-before,g),atol=1.e-10)
                    for field,i,lo,hi in [('N',0,2,8),('h',1,1,31),('sheet',2,1,31)]:
                        a,b = syn[band][i],ref[i]
                        ra,rb = rms(a,lo,hi),rms(b,lo,hi)
                        ratios.append(dict(**info,field=field,ratio=ra/rb,correlation=prod(a,b,lo,hi)/ra/rb))
    save(OUT/'seismic.csv',rows)
    save(OUT/'ratios.csv',ratios)
    save(OUT/'deep.csv',deep)


if __name__=='__main__':
    cases = [*available(),next(sources())]
    bounds(cases)
    density(cases)
