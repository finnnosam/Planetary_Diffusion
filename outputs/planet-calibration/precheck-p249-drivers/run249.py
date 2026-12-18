"""Transport pass 248 material and trace its contribution to flow, without changing trench inputs."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p248-inheritance'))
from replay248 import (Thermal, Exchange, injection, transport, check, Events, events, data, path as prior,
                       mf, R, kernels, save, SOURCES, OUT as LAST)
from match244 import select, nearest, PAIRS
from profiles247 import response, PROFILES
from compare247 import read

OUT = LAST.parent/'earth-drivers-249'
OUT.mkdir(exist_ok=True)
NAMES = ('Farallon','Izanagi')
LABELS = ('far_age','far_rest','iza_age','iza_rest')


def folder(name,mode,n=48,refine=1,degree=8):
    return OUT/f'{name}-{mode}-{n}-{refine}-{degree}'


def coordinate(g):
    lon,theta = np.meshgrid(np.arange(2*g.n)*g.delta,(np.arange(g.n)+.5)*g.delta)
    return np.sin(theta)*np.sin(lon+np.radians(65))*R/1.e3


def windows(e):
    d = e.d
    return (d['burial']>=100)&(d['burial']<125)


def marked(e):
    earth = data('earth')
    d = e.d
    for pair in PAIRS:
        _,km = nearest(d,earth,d['burial'],select(earth,pair))
        yield select(d,pair)&(km<=150)


def weights(g,e,detail):
    w = windows(e)
    if detail:
        return np.stack([select(e.d,pair)&dates for pair in PAIRS for dates in (w,~w)])
    y = coordinate(g)[e.bins]
    return np.stack([tag*w*v for tag in marked(e) for v in (1.,y)])


def tagged_events(e,j):
    return Events('',{k:v[j] for k,v in e.d.items()})


def mantle(mode,n,refine,degree):
    if mode.startswith('jump'):
        depth = int(mode[4:])
        assert depth in (800,1000,1200)
        base,visc = PROFILES['sh08']
        boundary = 1-depth*1000/R
        # Sample the original piecewise profile on the union of the old
        # and new interfaces, and replace only the segment over the jump.
        b = np.unique(np.r_[base,boundary])
        eta = visc[np.searchsorted(base,b,side='right')-1].copy()
        above = np.searchsorted(base,1-660e3/R,side='right')-1
        eta[(b>=boundary)&(b<base[above])] = visc[above]
        PROFILES[mode] = b,eta
        return Thermal(n,refine,degree,profile=mode)
    return Thermal(n,refine,degree)


def sheet(g,x,mode,l):
    if mode=='open':
        return np.zeros(x.shape[1],complex)
    assert mode in ('partial','forward') or mode.startswith('jump')
    return (g.p.interface_load[mf.alm_l(l)].T*x).sum(0)


def endpoint(g,x,mode):
    if mode=='open':
        k = kernels('sh08',tuple(g.r))[0]
        return np.stack([k.geoid(x),k.surface(x)[0]/3300,sheet(g,x,mode,31)])
    return response(g.p,x)


def velocity(g,ex,e,t,x,mode):
    s = sheet(g,x,mode,g.limit)
    q = g.flux(x,s)
    vol,heat = injection(g,e,t,1.)
    extra = ex.flux(vol)
    for v,w in zip(q,extra):
        v += w
    cfl,err = check(q,g.volume,g.layer,vol)
    defect = abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum())
    assert max(err,defect)<1.e-10 and not q[0][-1].any()
    return q,max(1,int(np.ceil(cfl/.45))),heat,max(err,defect)


def run(name,mode,n=48,refine=1,degree=8):
    dest = folder(name,mode,n,refine,degree)
    dest.mkdir(exist_ok=True)
    g = mantle(mode,n,refine,degree)
    if name=='repaired':
        with np.load(OUT/'repaired.npz') as f:
            e = Events(name,dict(f))
        e.bins = g.bin(e.d['cross'])
    else:
        e = events(name,'empty',g)
    ex = Exchange(g)
    detail = name!='repaired' and mode=='partial' and (n,refine,degree)==(48,1,8)
    tape = prior(name,'empty')
    if detail:
        states = np.load(tape/'states.npy',mmap_mode='r')
    w = weights(g,e,detail)
    if detail:
        groups = [tagged_events(e,j) for j in w]
    c = np.zeros(g.shape)
    tags = np.zeros((len(w),*g.shape))
    lost = np.zeros(len(w))
    supplied = np.zeros(len(w))
    captured = []
    rows = []
    paid = export = 0.
    for t in range(249,-1,-1):
        if detail:
            np.testing.assert_array_equal(c,states[t])
        x = g.thermal(c,degree)+g.incoming(e,t+1,degree)
        if detail and t<150:
            loads = [g.thermal(v,degree)+g.incoming(a,t+1,degree) for v,a in zip(tags,groups)]
            captured.append(np.stack([x,*loads]))
        q,sub,heat,err = velocity(g,ex,e,t,x,mode)
        take = (e.enter>=t)&(e.enter<t+1)
        ij = tuple(v[take] for v in e.bins)
        src = np.zeros((len(w),*heat.shape))
        for r,j in zip(src,w):
            np.add.at(r,ij,e.d['mass'][take]*j[take])
        supplied += src.sum((1,2))
        active = detail or t<125
        for _ in range(sub):
            if active:
                for i,a in enumerate(tags):
                    lost[i] += sum(transport(a,g.volume,q,1./sub,carrier=c))
                    a[g.layer] += src[i]*(1./sub)/g.volume[g.layer]
            export += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        paid += heat.sum()
        g.conduct(c,1.)
        if active:
            for a in tags:
                g.conduct(a,1.)
        terr = abs((c*g.volume).sum()+export-paid)/max(paid,1.)
        scale = np.full(len(w),max(paid,1.))
        if not detail:
            scale[1::2] *= R/1.e3
        debt = abs((tags*g.volume).sum((1,2,3))+lost-supplied)/scale
        assert min(c.min(),tags[::1 if detail else 2].min())>=0.
        assert max(terr,debt.max(),err)<1.e-10
        rows.append(dict(t=t,thermal=terr,labels=debt.max(),volume=err,paid=paid,export=export,sub=sub))
        if t%50==0:
            print(dest.name,t,sub,flush=True)
    np.testing.assert_allclose(paid,e.d['mass'][e.enter>=0].sum(),rtol=1.e-11)
    x = g.thermal(c,31)+g.incoming(e,0,31)
    y = endpoint(g,x,mode)
    if detail:
        with np.load(tape/'final.npz') as f:
            np.testing.assert_array_equal(f['c'],c)
            np.testing.assert_allclose(f['y'],y,atol=1.e-8)
        np.save(dest/'drivers.npy',np.stack(captured[::-1]))
    else:
        z = (R-g.r[:-8])/1e3
        band = (z>=1700)&(z<2500)
        results = []
        for i,pair in enumerate(NAMES):
            m,start = tags[2*i:2*i+2,band]*g.volume[band]
            shift = (-1)**i*((m*coordinate(g)).sum()-start.sum())/m.sum()
            results.append(dict(pair=pair,kg=m.sum(),km=shift,admitted=supplied[2*i],
                                share=m.sum()/supplied[2*i]))
        save(dest/'motion.csv',results)
        print([(a['pair'],round(a['km'],1)) for a in results])
    np.savez(dest/'final.npz',r=g.r,x=x,y=y)
    save(dest/'budget.csv',rows)
    print(dest.name,'complete')


if __name__=='__main__':
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
