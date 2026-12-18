"""Separate the effect on the density field from the effect on its gravity response."""
import csv
import numpy as np
from flow245 import (OUT, PATHS, R, RADII, K, PARTIAL, L, DEPTHS, metrics, rms, prod, save,
                     compare_depth, response, sources, earth, data, deposit)
from limits244 import pieces
from budget244 import gradients, transition


def reference(name):
    if name=='earth':
        return next(sources())[2]
    with np.load(PATHS[name]/'loads.npz') as f:
        return f['loads']


def sheet(x):
    return (PARTIAL.interface_load[L].T*x).sum(0)


def records():
    for name in ('continuity','local','earth'):
        a = reference(name)
        yield name,'original',a,sheet(a)
        v = deposit(data(name))[0]
        yield name,'unmerged',v,sheet(v)
        for path in sorted(OUT.glob(name+'-*.npz'),key=lambda p:(not p.stem.endswith('-48-1-1-8'),p.name)):
            with np.load(path) as f:
                yield name,path.stem[len(name)+1:],f['x'],f['s']


def main():
    refs = {}
    for tag in ('smean2','s40rts'):
        _,ls = earth.density_loads(tag,False,300.)
        refs[tag] = pieces(R-np.array([z for z,_ in ls])*1e3,np.stack([a for _,a in ls]))
    scores,depths,seismic,balances,errors = [],[],[],[],[]
    bases = {}
    for name,arm,x,s in records():
        n,h = response(x,s)
        same,hs = response(x,sheet(x))
        if arm=='original':
            base,n0,h0 = x,n,h
            np.testing.assert_allclose(n,PARTIAL.geoid(x),atol=1e-7)
            np.testing.assert_allclose(h,PARTIAL.surface(x)[0]/3300,atol=1e-7)
        mode = arm.split('-')[0]
        if arm.endswith('-48-1-1-8'):
            bases[name,mode] = n,h
        if arm not in ('original','unmerged'):
            with (OUT/(name+'-'+arm+'.csv')).open() as f:
                log = list(csv.DictReader(f))
            assert len(log)==250
            vals = {key:max(float(r[key]) for r in log) for key in ('error','peak','cfl','sub')}
            vals.update({k:float(log[-1][k]) for k in ('supplied','upper_exit','lower_exit','above','deep',
                         'flow_err','cell_err','injected','displaced','return_err','max_c') if k in log[-1]})
            balances.append(dict(source=name,run=arm,**{k:vals.get(k) for k in ('error','peak','cfl','sub',
                'supplied','upper_exit','lower_exit','above','deep','flow_err','cell_err','injected',
                'displaced','return_err','max_c')}))
            if (name,mode) in bases:
                a,b = bases[name,mode]
                errors.append(dict(source=name,run=arm,geoid_m=rms(n-a),relief_m=rms(h-b,1,31),
                                   vs_original=rms(n-n0),relief_vs_original=rms(h-h0,1,31)))
        for tag,u,v,y in [('actual',n,h,s),('partial',same,hs,sheet(x)),('open',K.geoid(x),K.surface(x)[0]/3300,s*0)]:
            scores.append(dict(source=name,run=arm,response=tag,**metrics(u,v),**transition(y)))
        for obs,g in gradients(n0,n).items():
            subtotal = 0.
            for band,lo,hi in DEPTHS[1:]:
                z = (R-RADII)/1000
                dx = (x-base)*((z>=lo)&(z<hi))[:,None]
                dn = PARTIAL.geoid(dx)
                depths.append(dict(source=name,run=arm,obs=obs,band=band,delta=prod(dn,g),
                                   degree2=prod(dn,g,2,2),degree4=prod(dn,g,4,4)))
                subtotal += prod(dn,g)
            dn = n-same
            depths.append(dict(source=name,run=arm,obs=obs,band='sheet change',delta=prod(dn,g),
                               degree2=prod(dn,g,2,2),degree4=prod(dn,g,4,4)))
            np.testing.assert_allclose(subtotal+prod(dn,g),prod(n-n0,g),atol=1.e-8)
        for band,signals in pieces(RADII,x).items():
            if band not in ('middle','deep'):
                continue
            a = signals[0]
            for tag,syn in refs.items():
                b = syn[band][0]
                for lo,hi in [(2,2),(4,4),(2,8)]:
                    u,v = rms(a,lo,hi),rms(b,lo,hi)
                    seismic.append(dict(source=name,run=arm,model=tag,band=band,lo=lo,hi=hi,
                            ratio=u/v,corr=prod(a,b,lo,hi)/(u*v),error=rms(a-b,lo,hi),synthetic=u,proxy=v))
    for filename,rows in [('gravity',scores),('attribution',depths),('seismic',seismic),
                          ('checks',balances),('refinement',errors)]:
        save(OUT/(filename+'.csv'),rows)


if __name__=='__main__':
    main()
