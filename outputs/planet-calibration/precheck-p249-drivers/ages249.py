"""Resolve displacement from the younger burial intervals in the same flow."""
import sys
import numpy as np
from run249 import (R, Thermal, Exchange, PAIRS, NAMES, events, prior, folder, velocity,
                    tagged_events, transport, marked, select, windows, save, read)
from split249 import accumulate


def parts(g,x,q):
    upper = (R-g.r)<1700.e3
    fields = [np.stack(g.flow(a*mask[:,None])[1:],axis=-1)
              for a in x[1:] for mask in (upper,~upper)]
    return np.stack(fields,axis=-2)


def younger(name,g,e,w):
    # Nothing buried after 100 Ma has arrived at the start of that year.
    dest = folder(name,'partial')
    states = np.load(prior(name,'empty')/'states.npy',mmap_mode='r')
    base = np.load(dest/'drivers.npy',mmap_mode='r')[:125,0]
    loads = np.zeros((125,5,*base.shape[1:]),dtype=complex)
    loads[:,0] = base
    groups = [tagged_events(e,j) for j in w]
    tracer = np.zeros((len(w),*g.shape))
    supplied = np.zeros(len(w))
    lost = np.zeros(len(w))
    ex = Exchange(g)
    for t in range(99,-1,-1):
        c = states[t].copy()
        for j,a in enumerate(tracer):
            loads[t,j+1] = g.thermal(a,g.limit)+g.incoming(groups[j],t+1,g.limit)
        q,sub,heat,_ = velocity(g,ex,e,t,base[t],'partial')
        src = np.zeros((len(w),*heat.shape))
        take = (e.enter>=t)&(e.enter<t+1)
        ij = tuple(v[take] for v in e.bins)
        for r,mask in zip(src,w):
            np.add.at(r,ij,e.d['mass'][take]*mask[take])
        supplied += src.sum((1,2))
        for _ in range(sub):
            for j,a in enumerate(tracer):
                lost[j] += sum(transport(a,g.volume,q,1./sub,carrier=c))
                a[g.layer] += src[j]*(1./sub)/g.volume[g.layer]
            transport(c,g.volume,q,1./sub)
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        for a in tracer:
            g.conduct(a,1.)
        assert tracer.min()>=0.
        np.testing.assert_allclose((tracer*g.volume).sum((1,2,3))+lost,supplied,rtol=1.e-10)
        if t%25==0:
            print('young',name,t)
    return loads


def main(name):
    g = Thermal()
    e = events(name,'empty',g)
    age = e.d['burial']
    w = [select(e.d,pair)&(age>=lo)&(age<lo+50) for pair in PAIRS for lo in (0,50)]
    ans = accumulate(name,g,e,younger(name,g,e,w),8,parts)
    dest = folder(name,'partial')
    rows = []
    for i,(pair,sel) in enumerate(zip(NAMES,marked(e))):
        a = next(row for row in read(dest/'split.csv')
                 if row['selection']=='matched' and row['pair']==pair and row['lo']=='100')
        mass = float(a['kg'])
        v = ans[sel&windows(e)].sum(0)
        np.testing.assert_allclose(v[0],mass,rtol=1.e-10)
        np.testing.assert_allclose(v[1]*(-1)**i/mass,float(a['diffusion']),atol=.001)
        by_age = v[2:].reshape(2,2,2)[i]*(-1)**i/mass
        prefix = ('far','iza')[i]
        for j,layer in enumerate(('shallow','deep')):
            def total(k):
                return sum(float(a[f'{prefix}_{k}_{layer}_{b}']) for b in ('direct','sheet'))
            young,middle = by_age[:,j]
            rows.append(dict(source=name,pair=pair,layer=layer,young=young,middle=middle,
                             cohort=total('age'),old=total('rest')-young-middle))
    save(dest/'ages.csv',rows)
    print(rows)


if __name__=='__main__':
    main(sys.argv[1])
