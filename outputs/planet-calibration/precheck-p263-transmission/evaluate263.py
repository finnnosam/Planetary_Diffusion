"""Separate changes in the density history from changes in the observation operator."""
from functools import lru_cache
from variants263 import profile,directory,NAMES
from common263 import (Compare,KEYS,CODES,read,inputs,grid,OUT,PRIOR,np,mf,save,W,
                       SCALES,points,in_box,BOXES,metrics,prod,rms)
from score262 import columns,reference
from parcels244 import transport


@lru_cache(None)
def box(name):
    p,w = points(90)
    i = in_box(p,BOXES[name])
    return mf.point_alm(p[i],w[i]/w[i].sum(),31)*SCALES['long']*W/1.e6


def evaluate(k,x):
    h = k.surface(x)[0]/3300
    return metrics(k.geoid(x),h)


def measure(file,name,code):
    d = inputs(code)
    n = int(file.stem.split('-')[3])
    g = grid(n,'open',profile(name))
    g0 = grid(n,'open')
    log = read(file.with_suffix('.csv'))
    error = max(float(row['error']) for row in log)
    assert error<1.e-10 and min(float(row['gap']) for row in log)>=0.
    np.testing.assert_allclose([float(row['tw']) for row in log],15.)
    with np.load(file) as f:
        x = f['x'][0]
        p,z,ids,peak,live = [f[k] for k in ('pos','z','ids','maximum','live')]
        np.testing.assert_array_equal(f['radii'],g.r)
        np.testing.assert_allclose(g.loads(p,z,d['mass'][ids]*live)+g.loads(f['hp'],f['hz'],-f['hm']),
                                   x,rtol=1.e-7,atol=.001)
    m = d['mass'][ids]
    t = d['burial'][ids]
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    angle = np.degrees(np.arccos((p*entry).sum(1).clip(-1,1)))
    far = (d['donor'][ids]==902)&(d['host'][ids]==101)
    target = (t>=100)&(t<125)
    deep = (z>=1700.e3)&(z<2500.e3)
    entered = far&deep&in_box(p,BOXES['atl'])&~in_box(entry,BOXES['atl'])&(peak>=2500.e3)
    def avg(a,take=target):
        return np.average(a[take],weights=m[take])
    direct = evaluate(g.k,x)
    common = evaluate(g0.k,x)
    q = (g.z>=1700.e3)&(g.z<2500.e3)
    a = x[q].sum(0)
    b = x[(g.z>=660.e3)&(g.z<1700.e3)].sum(0)
    s = x[g.z>=2500.e3].sum(0)
    meta = dict(name=name,code=code,n=n)
    stats = dict(**meta,error=error,depth=avg(z)*.001,passed=avg(peak>=2500.e3),angle=avg(angle),
                 far_angle=avg(angle,far&target),far_pass=avg(peak>=2500.e3,far&target),
                 entered=(m[entered]*live[entered]).sum()/1.e19,
                 **columns(g.z/1.e3,x),midcar=np.vdot(box('carib'),b).real,
                 basecar=np.vdot(box('carib'),s).real,atl_long=np.vdot(box('atl'),a).real,
                 **{k:prod(a,v)/rms(a)/rms(v) for k,v in reference.items()},
                 **direct,commonC=common['chambat_VR'],commonN=common['nakiboglu_VR'],
                 commonLong=common['long_m'],commonRms=common['rms'])
    dated = []
    for lo in range(25,201,25):
        use = (t>=lo)&(t<lo+25)
        dated.append(dict(**meta,lo=lo,depth=avg(z,use)/1.e3,passed=avg(peak>=2500.e3,use),angle=avg(angle,use),
                          lost=avg(1.-live,use),far_depth=avg(z,use&far)/1.e3,far_angle=avg(angle,use&far)))
    return stats,dated


def main():
    rows,obs,dated = [],[],[]
    for name in NAMES:
        folder = directory(name) if name!='sh08' else PRIOR
        c = Compare(profile(name))
        for key in KEYS:
            x = c.load(key)
            a = c.coeff(key,'middle')[c.at,1]*SCALES['long']
            obs.append(dict(name=name,key=key,speed=1000*np.sqrt(mf.gradient_power(a,31)),**evaluate(c.k,x)))
        for code in CODES:
            for file in sorted(folder.glob(code+'-limited-262-*-*-2048-open.npz')):
                stats,travel = measure(file,name,code)
                rows.append(stats)
                dated.extend(travel)
                print(name,code,stats['n'],round(stats['atl'],2),round(stats['chambat_VR'],3),flush=True)
        c.coeff.cache_clear()
        c.load.cache_clear()
    assert len(rows)==22, 'Run all 18 viscosity interventions and four controls first'
    for name,table in dict(results=rows,operators=obs,cohorts=dated).items():
        save(OUT/(name+'.csv'),table)


if __name__=='__main__':
    main()
