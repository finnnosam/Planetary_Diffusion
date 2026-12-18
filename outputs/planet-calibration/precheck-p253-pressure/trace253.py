"""Project present deep material onto both seismic fields and trace it to entry."""
import numpy as np
from pressure253 import R, L, save
from flow245 import synth, prod, transport, check
from compare248 import references
from compare247 import band
from trace248 import reverse
from run249 import injection

KEYS = ('deep','smean2','s40rts','mid','base')


def weights(g,x,c):
    # Value per kg of each transported label. The signed projections are
    # dimensionless fractions of observed degree-four power.
    z = (R-g.r[:-8])/1.e3
    deep = (z>=1700)&(z<2500)
    gain = g.p.geoid_kernels()[0][4,:-8]*g.factor[:-8]*deep
    a = band(g.p,x,1700,2500)
    f = np.zeros((*g.shape,len(KEYS)))
    f[...,0] = deep[:,None,None]
    f[...,3] = ((z>=1000)&(z<1700))[:,None,None]
    f[...,4] = (z>=2500)[:,None,None]
    for model,kind,b in references():
        if kind!='signed':
            continue
        power = prod(b,b,4,4)
        u = synth(np.where(L==4,b,0j),g.n,31)
        u -= (u*g.area).sum()/(4*np.pi)
        w = gain[:,None,None]*u/(4*np.pi*power)
        f[...,KEYS.index(model)] = w
        np.testing.assert_allclose((w*c*g.volume).sum(),prod(a,b,4,4)/power,atol=1.e-11)
    return f


def backward(dest,g,e,ex,tape,fields,c,x):
    f = weights(g,x,c)
    value = f*(c*g.volume)[...,None]
    np.savez(dest/'location.npz',value=value,r=g.r[:-8])
    buf = np.empty_like(f)
    ans = np.zeros((len(e.enter),len(KEYS)))
    stack = np.empty((1,*g.shape))
    for t in range(len(tape)):
        state = tape[t].copy()
        q = g.flux(*fields[t])
        vol,heat = injection(g,e,t,1.)
        for v,w in zip(q,ex.flux(vol)):
            v += w
        cfl,err = check(q,g.volume,g.layer,vol)
        sub = max(1,int(np.ceil(cfl/.45)))
        assert err<1.e-10
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        for i in range(sub):
            stack[i] = state
            transport(state,g.volume,q,1./sub)
            state[g.layer] += heat*(1./sub)/g.volume[g.layer]
        g.conduct(state,1.)
        np.testing.assert_array_equal(state,c)
        c = tape[t]
        for j in range(len(KEYS)):
            a = np.ascontiguousarray(f[...,j])
            g.conduct(a,1.)
            f[...,j] = a
        take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
        ij = tuple(v[take] for v in e.bins)
        for i in range(sub-1,-1,-1):
            ans[take] += f[g.layer][ij]/sub
            reverse(stack[i],g.volume,q,1./sub,f,buf)
            f,buf = buf,f
        if t%100==0:
            print(dest.name,'reverse',t,flush=True)
    share = ans[:,[0,3,4]]
    assert share.min()>-1.e-12 and share.sum(1).max()<1.+1.e-10
    ans *= e.d['mass'][:,None]
    residual = abs(ans.sum(0)-value.sum((0,1,2)))/abs(value).sum((0,1,2))
    assert residual.max()<1.e-9,residual
    np.savez(dest/'trench.npz',ans=ans,residual=residual,enter=e.enter,
             **{k:e.d[k] for k in ('burial','donor','host','pos','age','speed','mass')})
