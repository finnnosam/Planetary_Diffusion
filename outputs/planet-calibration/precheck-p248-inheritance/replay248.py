"""Pass 247 diffusive mantle with an optional older trench history. No surface feedback."""
import sys
from pathlib import Path
import numpy as np
from prior248 import OUT
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p247-basal'))
from profiles247 import (OUT as BEFORE, R, L, mf, observed, kernels, response, score, places,
                         save, prod, rms, OBS, MODELS, SOURCES)
from thermal247 import Thermal
from run245 import Events, Exchange, injection, transport, check, DIP, data


def history(start,rotate=False):
    with np.load(OUT/'prior.npz') as f:
        a = {k:np.repeat(f[k][f['stage']<=start],5,axis=0) for k in f.files}
    a['burial'] = a.pop('stage')-np.tile(np.arange(1,6),len(a['mass'])//5)
    a['confirmation'] = a['burial']
    if rotate:
        for key in ('pos','direction'):
            a[key][:,:2] *= -1
    ang = 660.e3/np.tan(DIP)/R
    a['cross'] = np.cos(ang)*a['pos']+np.sin(ang)*a['direction']
    return a


def events(name,case,g,start=500):
    if name=='prior':
        d = history(start)
    else:
        d = data(name)
        d.setdefault('confirmation',d['burial'])
        if case!='empty':
            a = history(start,case=='rotated')
            d = {k:np.concatenate((d[k],a[k])) for k in a}
    e = Events(name,d)
    e.bins = g.bin(d['cross'])
    return e


def flow(g,e,exchange,c,t):
    x = g.thermal(c,g.limit)+g.incoming(e,t+1,g.limit)
    q = g.flow(x)
    vol,heat = injection(g,e,t,1.)
    extra = exchange.flux(vol)
    for v,w in zip(q,extra):
        v += w
    cfl,err = check(q,g.volume,g.layer,vol)
    defect = abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum())
    assert max(err,defect)<1.e-10 and not q[0][-1].any()
    return q,max(1,int(np.ceil(cfl/.45))),heat,max(err,defect)


def path(name,case,start=500,n=48,degree=8):
    return OUT/f'{name}-{case}-{start}-{n}-{degree}'


def run(name,case,start=500,n=48,degree=8):
    assert case in ('empty','aligned','rotated')
    g = Thermal(n,1,degree)
    ex = Exchange(g)
    e = events(name,case,g,start)
    prior = name=='prior'
    first,last = (start,250) if prior else (250,0)
    folder = path(name,case,start,n,degree)
    folder.mkdir(exist_ok=True)
    c = np.zeros(g.shape)
    tracer = None
    if case!='empty' and not prior:
        with np.load(path('prior','aligned',start,n,degree)/'final.npz') as f:
            c[:] = np.roll(f['c'],n if case=='rotated' else 0,axis=2)
        tracer = c.copy()
    initial = (c*g.volume).sum()
    supplied = exported = old_input = old_exit = 0.
    rows = []
    record = n==48 and degree==8 and case!='rotated' and start==500
    if record:
        states = np.lib.format.open_memmap(folder/'states.npy',mode='w+',dtype=float,shape=(first-last,*g.shape))
    older = e.d['burial']>=250
    for t in range(first-1,last-1,-1):
        if record:
            states[t-last] = c
        q,sub,heat,defect = flow(g,e,ex,c,t)
        if tracer is not None:
            # Include cold that had yet to cross 660 km when the histories met.
            take = older&(e.enter>=t)&(e.enter<t+1)
            old = np.zeros_like(heat)
            np.add.at(old,tuple(v[take] for v in e.bins),e.d['mass'][take])
            old_input += old.sum()
        for _ in range(sub):
            if tracer is not None:
                old_exit += sum(transport(tracer,g.volume,q,1./sub,carrier=c))
                tracer[g.layer] += old*(1./sub)/g.volume[g.layer]
            exported += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        supplied += heat.sum()
        g.conduct(c,1.)
        error = abs((c*g.volume).sum()+exported-initial-supplied)/max(1.,initial+supplied)
        terr = 0.
        if tracer is not None:
            g.conduct(tracer,1.)
            terr = abs((tracer*g.volume).sum()+old_exit-initial-old_input)/(initial+old_input)
            assert tracer.min()>=0. and (tracer-c).max()<1.e-10
        assert max(error,terr)<1.e-10 and c.min()>=0.
        rows.append(dict(t=t,sub=sub,error=error,old_error=terr,volume=defect,supplied=supplied,
                         initial=initial,exported=exported,old_input=old_input,old_exit=old_exit))
        if t%50==0:
            print(name,case,t,sub,flush=True)
    np.testing.assert_allclose(supplied,e.d['mass'][(e.enter>=last)&(e.enter<first)].sum(),rtol=1.e-11)
    if record:
        states.flush()
    x = g.thermal(c,31)+g.incoming(e,last,31)
    y = response(g.p,x)
    if case=='empty' and n==48 and degree==8:
        with np.load(BEFORE/'thermal'/f'{name}-diffuse-48-1-1-8.npz') as f:
            np.testing.assert_allclose(y,f['y'],atol=1.e-7)
    inherited = np.zeros_like(x)
    if tracer is not None:
        inherited = g.thermal(tracer,31)+g.incoming(Events('prior',history(start,case=='rotated')),0,31)
    np.savez(folder/'final.npz',c=c,x=x,y=y,r=g.r,inherited=inherited)
    save(folder/'budget.csv',rows)
    a = score(y)
    print(folder.name,*(round(a[k],3) for k in ('chambat_VR','nakiboglu_VR','pacific','indian','rms')))


if __name__=='__main__':
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
