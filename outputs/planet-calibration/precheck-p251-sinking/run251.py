"""Factorial history replays with an invariant dated Laramide tracer."""
from pathlib import Path as File
import sys
import numpy as np
sys.path.insert(0,str(File(__file__).resolve().parents[1]/'precheck-p250-paths'))
from path250 import (OUT as BEFORE, Thermal, Path, load, geometry, PAIRS, select, Exchange,
                     R, KM, transport, velocity, endpoint, read, save)
from run249 import mf
from sector248 import centroid

OUT = BEFORE.parent/'earth-sinking-251'
OUT.mkdir(exist_ok=True)
NAMES = dict(L='local',E='repaired')
KEYS = ('mass','area','speed','burial','pos','direction','donor','host','cross','confirmation','age')


def factors(d,target):
    older = d['burial']>=100
    far = select(d,PAIRS[0])
    return [older&far,older&~far,~older&~target]


def history(code,split=factors):
    items = []
    labels = []
    for source,name in NAMES.items():
        d = load(name)
        d.setdefault('confirmation',d['burial'])
        fixed = geometry(d)[1]['Laramide']
        groups = [*split(d,fixed),fixed]
        np.testing.assert_array_equal(np.sum(groups,axis=0),np.ones(len(fixed),int))
        assert len(groups)==len(code)+1
        chosen = np.array(list(code+'E'))
        index = np.argmax(groups,axis=0)
        j = chosen[index]==source
        items.append({k:d[k][j] for k in KEYS if k in d})
        labels.append(index[j])
    d = {k:np.concatenate([v[k] for v in items]) for k in items[0]}
    tag = np.concatenate(labels)
    target = (tag==len(code))&(d['burial']>=75)
    return d,tag,target


def directory(code,mode,degree):
    return OUT/f'{code}-{mode}-{degree}'


def trace(g,a,z):
    m = a*g.volume
    layers = m.sum((1,2))
    d = layers.sum()
    xyz = m.sum(0)
    lat = np.pi/2-(np.arange(g.n)+.5)*g.delta
    lon = np.arange(g.n*2)*g.delta
    w = np.cos(lat)@xyz
    x,y = centroid(np.array([w@np.cos(lon),w@np.sin(lon),xyz.sum(1)@np.sin(lat)]))
    return dict(kg=d,depth=(layers@z)/d,deep=layers[(z>=1700)&(z<2500)].sum()/d,
                upper=layers[z<1000].sum()/d,basal=layers[z>=2500].sum()/d,lon=x,lat=y)


def run(code,mode='both',degree=8,*,split=factors,account=None,inputs=None,stages=BEFORE/'stages.npz'):
    dest = directory(code,mode,degree)
    dest.mkdir(exist_ok=True)
    g = Thermal(48,1,degree)
    z = (R-g.r[:-8])/1.e3
    ex = Exchange(g)
    d,tag,target = history(code,split) if inputs is None else inputs
    e = Path(code,mode,d,tag==tag.max(),stages=stages)
    e.bins = g.bin(e.cross)
    assert not e.missing.any() and np.all(e.enter[target]>=0.)
    supply = d['mass'][target].sum()
    c = np.zeros(g.shape)
    a = np.zeros_like(c)
    lost = paid = export = admitted = area = 0.
    log,steps = [],[]
    if account:
        audit = account(g,e,tag,z,supply)
    for t in range(249,-1,-1):
        x = g.thermal(c,degree)+g.incoming(e,t+1,degree)
        q,sub,heat,err = velocity(g,ex,e,t,x,'partial')
        take = (e.enter>=t)&(e.enter<t+1)
        area += d['area'][take].sum()
        j = take&target
        src = np.zeros_like(heat)
        np.add.at(src,tuple(v[j] for v in e.bins),d['mass'][j])
        admitted += src.sum()
        if account:
            audit.start(t,x,q,take)
        for _ in range(sub):
            if account:
                audit.step(c,a,q,1./sub)
            if admitted:
                lost += sum(transport(a,g.volume,q,1./sub,carrier=c))
                a[g.layer] += src*(1./sub)/g.volume[g.layer]
            export += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        g.conduct(c,1.)
        if admitted:
            prior = (a*g.volume).sum((1,2))@z
            g.conduct(a,1.)
            obs = trace(g,a,z)
            diff = (obs['kg']*obs['depth']-prior)/supply
            steps.append(dict(t=t,**obs,admitted=admitted,lost=lost,diffusion=diff))
        if account:
            audit.finish(t,c,a,steps)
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
    y = endpoint(g,x,'partial')
    if code in ('LLL','EEE') and degree==8:
        r = next(v for v in read(BEFORE/'crossed.csv') if v['source']==NAMES[code[0]] and
                 v['mode']==mode and v['donor']=='repaired' and v['selection']=='75-99')
        np.testing.assert_allclose(obs['depth'],float(r['depth']),rtol=0,atol=.001)
        np.testing.assert_allclose(obs['deep']*obs['kg']/supply,float(r['deep']),atol=1.e-10)
    if account:
        with np.load(dest/'final.npz') as f:
            np.testing.assert_array_equal(x,f['x'])
            np.testing.assert_array_equal(a,f['a'])
        audit.save(dest)
    else:
        save(dest/'steps.csv',steps)
        save(dest/'checks.csv',log)
        np.savez(dest/'final.npz',x=x,y=y,r=g.r,a=a)
    print(dest.name,'done',obs['depth'],obs['deep']*obs['kg']/supply)


if __name__=='__main__':
    run(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else 'both',int(sys.argv[3]) if len(sys.argv)>3 else 8)
