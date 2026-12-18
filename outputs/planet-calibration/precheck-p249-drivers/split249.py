"""Split actual passive displacement by source pair, depth and boundary stress."""
import sys
import numpy as np
from run249 import (R, PAIRS, NAMES, LABELS, Thermal, Exchange, mf, prior,
                    events, velocity, sheet, transport, folder, coordinate, marked, select, save, read)
from trace248 import reverse
from drift248 import carry

ORIGINS = (*LABELS,'others')
DRIVERS = [f'{name}_{depth}_{cause}' for name in ORIGINS for depth in ('shallow','deep')
           for cause in ('direct','sheet')]
TERMS = ['diffusion',*DRIVERS,'return','wave1','wave2','wave3_4','wave5_8']


def parts(g,x,q):
    shallow = (R-g.r)<1700.e3
    def horizontal(a,s):
        return np.stack(g.flux(a,s)[1:],axis=-1)
    fields = []
    zero = np.zeros_like(x[0])
    for group in [*x[1:],x[0]-x[1:].sum(0)]:
        for mask in (shallow,~shallow):
            a = group*mask[:,None]
            s = sheet(g,a,'partial',g.limit)
            fields.extend((horizontal(a,zero[0]),horizontal(zero,s)))
    by_wave = []
    degree = mf.alm_l(g.limit)
    for lo,hi in [(1,1),(2,2),(3,4),(5,8)]:
        a = x[0]*((degree>=lo)&(degree<=hi))
        by_wave.append(horizontal(a,sheet(g,a,'partial',g.limit)))
    total = sum(by_wave)
    assert abs(total-sum(fields)).max()<1.e-10*max(abs(total).max(),1.)
    residual = np.stack(q[1:],axis=-1)-total
    return np.stack([*fields,residual,*by_wave],axis=-2)


def accumulate(name,g,e,loads,width,resolve):
    ex = Exchange(g)
    tape = prior(name,'empty')
    states = np.load(tape/'states.npy',mmap_mode='r')
    coord = coordinate(g)
    z = (R-g.r[:-8])/1.e3
    f = np.zeros((*g.shape,width+2))
    f[...,0] = ((z>=1700)&(z<2500))[:,None,None]
    buf = np.empty_like(f)
    ans = np.zeros((len(e.enter),f.shape[-1]))
    stack = np.empty((1,*g.shape))
    for t,x in enumerate(loads):
        c = states[t].copy()
        q,sub,heat,_ = velocity(g,ex,e,t,x[0],'partial')
        drivers = resolve(g,x,q)
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        for i in range(sub):
            stack[i] = c
            transport(c,g.volume,q,1./sub)
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        # Diffusion is self-adjoint under the volume measure. Carry the
        # change in projected position across this operation separately.
        moment = f[...,0]*coord
        g.conduct(moment,1.)
        for j in range(f.shape[-1]):
            a = np.ascontiguousarray(f[...,j])
            g.conduct(a,1.)
            f[...,j] = a
        f[...,1] += moment-f[...,0]*coord
        take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
        ij = tuple(v[take] for v in e.bins)
        for i in range(sub-1,-1,-1):
            ans[take] += f[g.layer][ij]/sub
            reverse(stack[i],g.volume,q,1./sub,f,buf)
            carry(stack[i],g.volume,q,1./sub,f,buf,coord,drivers)
            f,buf = buf,f
        if t%25==0:
            print(name,t,flush=True)
    ans *= e.d['mass'][:,None]
    return ans


def main(name):
    g = Thermal()
    e = events(name,'empty',g)
    tape = prior(name,'empty')
    dest = folder(name,'partial')
    loads = np.load(dest/'drivers.npy',mmap_mode='r')
    ans = accumulate(name,g,e,loads,len(TERMS)-1,parts)
    with np.load(tape/'trace.npz') as a:
        mass,xyz = a['mass'],a['xyz']
    axis = np.array([np.sin(np.radians(65)),np.cos(np.radians(65)),0])*R/1.e3
    coord = coordinate(g)
    rows = []
    for i,matched in enumerate(marked(e)):
        for rule,sel in [('all',select(e.d,PAIRS[i])),('matched',matched)]:
            for lo in (75,100,125):
                j = sel&(e.d['burial']>=lo)&(e.d['burial']<lo+25)
                denom = mass[j].sum()
                # East at 115 E is the opposite axis from east at 65 W.
                v = ans[j].sum(0)/denom
                dx = ((xyz[j].sum(0)@axis)-(mass[j]@coord[e.bins][j]))/denom
                np.testing.assert_allclose(v[0],1.,atol=1.e-10)
                np.testing.assert_allclose(v[1:-4].sum(),dx,atol=.001)
                np.testing.assert_allclose(v[1]+v[-5:].sum(),dx,atol=.001)
                if i==0:
                    old = next(a for a in read(tape/'drift.csv') if a['selection']==rule and int(a['lo'])==lo)
                    np.testing.assert_allclose(float(old['km']),dx,atol=.001)
                values = dict(zip(TERMS,v[1:]*(-1)**i))
                rows.append(dict(pair=NAMES[i],selection=rule,lo=lo,kg=denom,km=dx*(-1)**i,
                                 admitted=e.d['mass'][j&(e.enter>=0)].sum(),**values))
    save(dest/'split.csv',rows)
    print(name,'closure passed')


if __name__=='__main__':
    main(sys.argv[1])
