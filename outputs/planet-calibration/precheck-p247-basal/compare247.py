"""Cross transport and stress, then isolate the missing negative anomaly."""
import csv
import numpy as np
from profiles247 import (OUT, OLD, R, RADII, L, prod, rms, save, SOURCES, MODELS, PROFILES,
                         kernels, observed, seismic, response, score, OBS)
from run247 import filename


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def archive(profile,source):
    return (OLD if profile=='sh08' else OUT/profile)/filename(source)


def checks(path):
    rows = read(path.with_suffix('.csv'))
    assert len(rows)==250
    errors = {k:max(abs(float(r[k])) for r in rows) for k in ('error','flow_err','cell_err','return_err')}
    assert max(errors.values())<1.e-10
    r = rows[-1]
    np.testing.assert_allclose(float(r['displaced']),float(r['injected']),rtol=1.e-10)
    return dict(**errors,**{k:r[k] for k in ('supplied','deep','lower_exit','upper_exit')})


def band(k,x,lo,hi):
    z = (R-k.r)/1000
    return k.geoid(x*((z>=lo)&(z<hi))[:,None])


def compare_density(rows,info,x):
    # Hold the measurement operator fixed across profiles and both data sets.
    k = kernels('sh08')[1]
    for model in MODELS:
        z,fast,slow = observed(model)
        j = kernels('sh08',tuple(R-z*1000))[1]
        for lo,hi in [(1000,1700),(1700,2850),(2500,2850)]:
            a = band(k,x,lo,hi)
            for kind,y in [('signed',fast+slow),('fast',fast)]:
                b = band(j,y,lo,hi)
                rows.append(dict(**info,model=model,kind=kind,top=lo,bottom=hi,ratio=rms(a)/rms(b),
                    error=rms(a-b),corr=prod(a,b)/rms(a)/rms(b),
                    c2=prod(a,b,2,2)/rms(a,2,2)/rms(b,2,2),c4=prod(a,b,4,4)/rms(a,4,4)/rms(b,4,4)))


def contributions(rows,info,a,s):
    # Allocate squared error change to fast-field correction and slow proxy.
    cold = s['fast'][0]-a
    slow = s['slow'][0]
    for name,o in OBS.items():
        g = (2*o-a-s['signed'][0])/prod(o,o)
        total = prod(g,cold)+prod(g,slow)
        np.testing.assert_allclose(total,(rms(a-o)**2-rms(s['signed'][0]-o)**2)/prod(o,o),atol=1.e-9)
        for term,d in [('fast',cold),('slow',slow),('slow_deep',s['deep'][0]),('slow_base',s['base'][0])]:
            rows.append(dict(**info,obs=name,term=term,delta=prod(g,d),l2=prod(g,d,2,2),l4=prod(g,d,4,4)))


def main():
    crossed,hybrid,density,split,budgets = [],[],[],[],[]
    for source in SOURCES:
        with np.load(archive('sh08',source).with_suffix('.npz')) as f:
            start = f['x']
        for profile in PROFILES:
            info = dict(source=source,profile=profile)
            path = archive(profile,source)
            budgets.append(dict(**info,**checks(path)))
            with np.load(path.with_suffix('.npz')) as f:
                x = f['x']
            k = kernels(profile)[1]
            a = response(k,x)
            for case,b in [('fixed',response(k,start)),('transport',response(kernels('sh08')[1],x)),('both',a)]:
                crossed.append(dict(**info,case=case,**score(b)))
            compare_density(density,info,x)
            for model in MODELS:
                s = seismic(profile,model)
                contributions(split,dict(**info,model=model),a[0],s)
                for label in ('base','deep','lower','slow'):
                    hybrid.append(dict(**info,model=model,added=label,**score(a+s[label])))
    for name,rows in [('crossed',crossed),('added',hybrid),('seismic',density),('split',split),('checks',budgets)]:
        save(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
