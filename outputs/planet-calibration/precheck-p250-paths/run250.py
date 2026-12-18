"""Recompute the full flow and trace surviving material back to the trench."""
import sys
import numpy as np
from path250 import (Thermal, Exchange, velocity, transport, endpoint, folder, old, Path, load,
                     geometry, AXIS, coordinate, save, R, read)
from trace248 import reverse


def trace(g,e,ex,tape,fields,target):
    z = (R-g.r[:-8])/1.e3
    coord = coordinate(g)
    f = np.zeros((*g.shape,2))
    f[...,0] = ((z>=1700)&(z<2500))[:,None,None]
    f[...,1] = f[...,0]*coord
    buf = np.empty_like(f)
    ans = np.zeros((len(e.enter),2))
    stack = np.empty((1,*g.shape))
    for t,c in enumerate(tape):
        q,sub,heat,_ = velocity(g,ex,e,t,fields[t],'partial')
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        for i in range(sub):
            stack[i] = c
            transport(c,g.volume,q,1./sub)
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        for j in range(f.shape[-1]):
            a = np.ascontiguousarray(f[...,j])
            g.conduct(a,1.)
            f[...,j] = a
        take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
        ij = tuple(v[take] for v in e.bins)
        for i in range(sub-1,-1,-1):
            ans[take] += f[g.layer][ij]/sub
            reverse(stack[i],g.volume,q,1./sub,f,buf)
            f,buf = buf,f
    m,end = (ans*e.d['mass'][:,None]).T
    src,cross = e.d['pos']@AXIS,e.cross@AXIS
    rows = []
    for label,j in target.items():
        assert (e.enter[j]<len(tape)).all()
        kg = m[j].sum()
        sign = -1 if label=='Izanagi' else 1
        def avg(v):
            return np.average(v[j],weights=m[j])
        paid = e.d['mass'][j&(e.enter>=0)].sum()
        total = (end[j].sum()/kg-avg(src))*sign
        before = avg(cross-src)*sign
        grid = avg(coord[e.bins]-cross)*sign
        rows.append(dict(pair=label,kg=kg,paid=paid,share=kg/paid,before=before,grid=grid,
                         after=total-before-grid,total=total,delay=avg(e.length/e.v)))
    return rows


def run(name,mode,n=48,degree=8):
    dest = folder(name,mode,n,degree)
    dest.mkdir(exist_ok=True)
    g = Thermal(n,1,degree)
    ex = Exchange(g)
    d = load(name)
    under,target = geometry(d)
    e = Path(name,mode,d,under)
    e.bins = g.bin(e.cross)
    c = np.zeros(g.shape)
    tape = np.empty((125,*g.shape))
    fields = {}
    paid = export = area = 0.
    checks = []
    for t in range(249,-1,-1):
        x = g.thermal(c,degree)+g.incoming(e,t+1,degree)
        if t<125:
            tape[t] = c
            fields[t] = x
        q,sub,heat,err = velocity(g,ex,e,t,x,'partial')
        area += d['area'][(e.enter>=t)&(e.enter<t+1)].sum()
        for _ in range(sub):
            export += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        paid += heat.sum()
        g.conduct(c,1.)
        terr = abs((c*g.volume).sum()+export-paid)/max(paid,1.)
        assert c.min()>=0 and max(err,terr)<1.e-10
        checks.append(dict(t=t,thermal=terr,volume=err,paid=paid,export=export,area=area))
    print(dest.name,'forward',paid)
    for key,value in [('area',area),('mass',paid)]:
        np.testing.assert_allclose(value+d[key][e.enter<0].sum(),d[key].sum(),rtol=1.e-11)
    x = g.thermal(c,31)+g.incoming(e,0,31)
    y = endpoint(g,x,'partial')
    rows = trace(g,e,ex,tape,fields,target)
    if mode=='original' and n==48 and degree==8:
        src = old(name,'partial')
        with np.load(src/'final.npz') as f:
            np.testing.assert_array_equal(f['x'],x)
            np.testing.assert_array_equal(f['y'],y)
        ref = read(src/('motion.csv' if name=='repaired' else 'split.csv'))
        for a in rows[:2]:
            b = next(q for q in ref if q['pair']==a['pair'] and q.get('selection','matched')=='matched'
                     and q.get('lo','100')=='100')
            np.testing.assert_allclose(a['kg'],float(b['kg']),rtol=1.e-10)
            np.testing.assert_allclose(a['after'],float(b['km']),atol=.001,rtol=0.)
    print(dest.name,[(r['pair'],round(r['after']),round(r['total'])) for r in rows])
    save(dest/'motion.csv',rows)
    save(dest/'budget.csv',checks)
    np.savez(dest/'final.npz',r=g.r,x=x,y=y)


if __name__=='__main__':
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
