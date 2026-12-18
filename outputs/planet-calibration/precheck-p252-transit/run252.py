"""Replay the three pass-251 inputs with matched source volume and transition forcing."""
import sys
import numpy as np
from boundary252 import OUT, LAST, Thermal, Boundary, R, save
from phase252 import Phase, finish
from run251 import history, Path, Exchange, BEFORE, trace, transport
from global251 import extra, STAGES
from path250 import load, geometry
from run249 import injection, check


def run(code,mode,degree=8,parts=1,detail=False,*,experiment=None):
    root = OUT if experiment is None else experiment.root
    dest = root/f'{code}-{mode}-{degree}-{parts}'
    dest.mkdir(exist_ok=True)
    g = Thermal(48,1,degree)
    if experiment is not None:
        assert parts==1
        experiment.prepare(g,mode)
    phase = Phase(g,mode) if mode in ('phase','linear','broad','spread') else None
    boundary = None if phase else Boundary(g,mode)
    dt = 1./parts
    l = 31 if mode=='transient' else degree
    z = (R-g.r[:-8])/1.e3
    ex = Exchange(g)
    if code=='local':
        d = load(code)
        target = geometry(d)[1]['Laramide']&(d['burial']>=75)
    else:
        d,_,target = history('EEE' if code=='whole' else code)
    stages = BEFORE/'stages.npz'
    if code=='whole':
        a = extra()
        d = {k:np.concatenate((v,a[k])) for k,v in d.items()}
        target = np.r_[target,np.zeros(len(a['mass']),bool)]
        stages = STAGES
    e = Path(code,'both',d,np.zeros_like(target),stages=stages)
    e.bins = g.bin(e.cross)
    assert not e.missing.any() and np.all(e.enter[target]>=0.)
    supply = d['mass'][target].sum()
    c = np.zeros(g.shape)
    a = np.zeros_like(c)
    lost = paid = export = admitted = area = 0.
    log,steps = [],[]
    if detail and experiment is not None:
        ledger = experiment.ledger(g,e)
    elif detail:
        from audit252 import Ledger
        ledger = Ledger(g,supply)
    for t in range(249,-1,-1):
        incoming = g.incoming(e,t+1,l)
        if experiment is not None:
            experiment.record(t,c)
        elif phase:
            phase.pending(e,t+1)
        vol,heat = injection(g,e,t,1.)
        extra_q = ex.flux(vol)
        take = (e.enter>=t)&(e.enter<t+1)
        area += d['area'][take].sum()
        j = take&target
        src = np.zeros_like(heat)
        np.add.at(src,tuple(v[j] for v in e.bins),d['mass'][j])
        admitted += src.sum()
        err = 0.
        if detail:
            ledger.start(t,c,src)
        for part in range(parts):
            x = g.thermal(c,l)+incoming
            if experiment is not None:
                s = experiment.evaluate(e,c,x,t+1,l)
            else:
                s = phase.load(c,l,t+1-part*dt) if phase else boundary.advance(x,dt)
            q = g.flux(x[:,boundary.low] if mode=='transient' else x,s)
            for v,w in zip(q,extra_q):
                v += w
            cfl,res = check(q,g.volume,g.layer,vol)
            err = max(err,res,abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum()))
            assert not q[0][-1].any()
            sub = max(1,int(np.ceil(cfl*dt/.45)))
            h = dt/sub
            for _ in range(sub):
                if detail:
                    ledger.step(c,q,extra_q,h,src)
                if admitted:
                    lost += sum(transport(a,g.volume,q,h,carrier=c))
                    a[g.layer] += src*h/g.volume[g.layer]
                export += sum(transport(c,g.volume,q,h))
                c[g.layer] += heat*h/g.volume[g.layer]
            if detail:
                ledger.diffuse(c,dt)
            else:
                g.conduct(c,dt)
            if admitted:
                g.conduct(a,dt)
        if detail:
            ledger.finish(c)
        if admitted:
            obs = trace(g,a,z)
            steps.append(dict(t=t,**obs,admitted=admitted,lost=lost))
        thermal = abs((c*g.volume).sum()+export-paid-heat.sum())/max(1.,paid+heat.sum())
        paid += heat.sum()
        tracer = abs((a*g.volume).sum()+lost-admitted)/supply
        assert min(a.min(),c.min())>=0. and (a-c).max()<1.e-10
        assert max(thermal,err,tracer)<1.e-10
        log.append(dict(t=t,volume=err,thermal=thermal,tracer=tracer,paid=paid,area=area))
        if t%100==0:
            print(dest.name,t,round(steps[-1]['depth']) if steps else '-')
    for key,value in [('area',area),('mass',paid)]:
        np.testing.assert_allclose(value,d[key][e.enter>=0].sum(),rtol=1.e-11)
    np.testing.assert_allclose(admitted,supply,rtol=1.e-12)
    x = g.thermal(c,31)+g.incoming(e,0,31)
    if experiment is not None:
        y = experiment.finish(dest,e,c,x,ex)
    elif phase:
        phase.pending(e,0)
        y = finish(g,x,phase.load(c,31,0))
        if not detail:
            save(dest/'temperature.csv',phase.rows)
    else:
        y = boundary.final(x)
    if (mode=='partial' and parts==1) or detail:
        ref = dest if detail else LAST/f'{code}-both-{degree}'
        values = dict(x=x,y=y,r=g.r,a=a)
        if code=='local' and not detail:
            ref = BEFORE/f'local-both-48-{degree}'
            del values['a']
        with np.load(ref/'final.npz') as f:
            for k,v in values.items():
                np.testing.assert_array_equal(v,f[k])
    if detail:
        ledger.save(dest)
    else:
        save(dest/'steps.csv',steps)
        save(dest/'checks.csv',log)
        np.savez(dest/'final.npz',x=x,y=y,r=g.r,a=a)
    print(dest.name,'done',obs['depth'],obs['deep']*obs['kg']/supply)


if __name__=='__main__':
    args = sys.argv[1:]
    run(*args[:2],*map(int,args[2:]))
