"""Separate inherited mass from its effect on the trajectories of younger slabs."""
import numpy as np
from replay248 import (R,L,OUT,OBS,SOURCES,MODELS,path,kernels,response,save,score,prod,rms,places,observed)
from compare247 import read,band


def load(folder):
    with np.load(folder/'final.npz') as a:
        return dict(a)


def references(lo=1700,hi=2500):
    for model in MODELS:
        z,fast,slow = observed(model)
        k = kernels('sh08',tuple(R-z*1000))[1]
        for label,x in [('signed',fast+slow),('fast',fast)]:
            yield model,label,band(k,x,lo,hi)


def metrics(a,b,lo=2,hi=8):
    u,v = rms(a,lo,hi),rms(b,lo,hi)
    return dict(ratio=u/v,corr=prod(a,b,lo,hi)/(u*v) if u*v else None,error=rms(a-b,lo,hi))


def main():
    scores,signals,effects,balances = [],[],[],[]
    for name in SOURCES:
        for degree in ([8,12] if name=='local' and path(name,'rotated',degree=12).joinpath('final.npz').exists() else [8]):
            ref = load(path(name,'empty',degree=degree))
            k = kernels('sh08',tuple(ref['r']))[1]
            for case,start in [('empty',500),('aligned',500),('rotated',500),('aligned',350)]:
                if start==350 and degree!=8:
                    continue
                folder = path(name,case,start,degree=degree)
                run = load(folder)
                x,y,z = run['x'],run['y'],run['inherited']
                key = dict(source=name,case=case,start=start,degree=degree)
                log = read(folder/'budget.csv')
                assert len(log)==250
                balances.append(dict(**key,**{col:max(float(r[col]) for r in log) for col in
                    ('error','old_error','volume')},**{col:log[-1][col] for col in
                    ('supplied','initial','old_input','old_exit','exported')}))
                scores.append(dict(**key,**score(y)))
                for part,a in [('net',x),('younger',x-z),('prior',z)]:
                    b = band(k,a,1700,2500)
                    for model,kind,o in references():
                        for lo,hi in [(2,2),(4,4),(2,8)]:
                            signals.append(dict(**key,part=part,model=model,kind=kind,lo=lo,hi=hi,
                                                **metrics(b,o,lo,hi)))
                before = ref['y'][0]
                if case=='empty':
                    continue
                old = k.geoid(z)
                indirect = k.geoid(x-z-ref['x'])
                np.testing.assert_allclose(before+old+indirect,y[0],atol=1.e-7)
                for obs,o in OBS.items():
                    g = (2*o-before-y[0])/prod(o,o)
                    for label,a in [('prior',old),('rerouting',indirect)]:
                        effects.append(dict(**key,obs=obs,part=label,delta=prod(g,a),d2=prod(g,a,2,2),
                                            d4=prod(g,a,4,4),m=rms(a),**places(a)))
    for name,rows in [('history',scores),('seismic',signals),('effect',effects),('checks',balances)]:
        save(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
