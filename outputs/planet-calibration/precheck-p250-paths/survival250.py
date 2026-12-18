"""Where did mass in the Laramide corridor go? Check the reverse result independently."""
import sys
import numpy as np
from path250 import (Thermal, Exchange, velocity, transport, folder, Path, load, geometry, coordinate,
                     save, R, read, nearest, BEFORE, AXIS)


def hybrid(name,donor):
    parts = []
    for source in (name,donor):
        d = load(source)
        d.setdefault('confirmation',d['burial'])
        j = geometry(d)[1]['Laramide']
        take = j if source==donor else ~j
        parts.append({k:v[take] for k,v in d.items()})
    return {k:np.concatenate([v[k] for v in parts]) for k in parts[0] if k in parts[1]}


def run(name,mode,donor=None):
    g = Thermal()
    ex = Exchange(g)
    d = load(name) if donor is None else hybrid(name,donor)
    under,target = geometry(d)
    e = Path(name,mode,d,under)
    e.bins = g.bin(e.cross)
    dest = folder(name,mode)
    sel = target['Laramide']
    with np.load(BEFORE/'supplement.npz') as a:
        _,km = nearest(d,dict(burial=a['t'],pos=a['xyz']),d['burial'],
                       (a['conv_mm_yr']>0)&np.isfinite(a['age']))
    w = np.stack([sel&(e.birth<75),sel&(e.birth>=75),sel&(km<=150),sel*(d['pos']@AXIS)])
    c = np.zeros(g.shape)
    tags = np.zeros((len(w),*g.shape))
    lost = np.zeros(len(w))
    paid = export = 0.
    for t in range(249,-1,-1):
        x = g.thermal(c,g.limit)+g.incoming(e,t+1,g.limit)
        q,sub,heat,_ = velocity(g,ex,e,t,x,'partial')
        if t<100:
            take = sel&(e.enter>=t)&(e.enter<t+1)
            ij = tuple(v[take] for v in e.bins)
            src = np.zeros((len(w),*heat.shape))
            for r,j in zip(src,w):
                np.add.at(r,ij,d['mass'][take]*j[take])
        for _ in range(sub):
            if t<100:
                for j,v in enumerate(tags):
                    lost[j] += sum(transport(v,g.volume,q,1./sub,carrier=c))
                    v[g.layer] += src[j]*(1./sub)/g.volume[g.layer]
            export += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        paid += heat.sum()
        g.conduct(c,1.)
        assert abs((c*g.volume).sum()+export-paid)<1.e-10*max(1.,paid)
        if t<100:
            for v in tags:
                g.conduct(v,1.)
    if donor is None:
        with np.load(dest/'final.npz') as saved:
            np.testing.assert_allclose(g.thermal(c,31)+g.incoming(e,0,31),saved['x'],atol=1.e-9,rtol=0.)
    z = (R-g.r[:-8])/1000
    m = tags*g.volume
    deep = (z>=1700)&(z<2500)
    y = m[:2,deep].sum(0)
    total = ((y*coordinate(g)).sum()-m[3,deep].sum())/y.sum()
    check = next(a for a in read(dest/'motion.csv') if a['pair']=='Laramide')
    if donor is None:
        assert abs(y.sum()-float(check['kg']))<1.e-10*float(check['paid'])
        assert abs(total-float(check['total']))<.001
    rows = []
    for label,weights in [('50-74',[1,0,0]),('75-99',[0,1,0]),('dated',[0,0,1]),('all',[1,1,0])]:
        tracer = np.einsum('i,ijkl->jkl',weights,m[:3])
        b = np.dot(weights,w[:3])
        supply = (b*d['mass']).sum()
        pending = (b*d['mass'])[e.enter<0].sum()
        out = np.dot(weights,lost[:3])
        assert tracer.min()>=0 and abs(tracer.sum()+out+pending-supply)<1.e-10*supply
        def fraction(mask):
            return tracer[mask].sum()/supply
        rows.append(dict(source=name,mode=mode,selection=label,kg=supply,pending=pending/supply,
                         upper=fraction(z<1000),mid=fraction((z>=1000)&(z<1700)),deep=fraction(deep),
                         basal=fraction(z>=2500),out=out/supply,
                         depth=(tracer.sum((1,2))@z)/tracer.sum()))
    if donor:
        for a,b in zip(rows,read(folder(donor,mode)/'retention.csv'),strict=True):
            np.testing.assert_allclose(a['kg'],float(b['kg']),rtol=1.e-12)
            a['donor'] = donor
    save(dest/('swap.csv' if donor else 'retention.csv'),rows)
    print(rows[-1])


if __name__=='__main__':
    run(*sys.argv[1:])
