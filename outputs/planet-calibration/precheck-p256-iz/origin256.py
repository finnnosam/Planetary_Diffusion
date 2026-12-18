"""Transpose actual passive transfers to the incoming events, retaining geographic attribution."""
import sys
import numpy as np
import ducc0
from run256 import Pair, R, OUT, save, transport, base
from global256 import region, synth, L, prod, OBS, observed, kernels, RADII
from compare247 import band
from trace248 import reverse
from flow245 import synth as native


def weights(g,x,c):
    z = (R-g.r[:-8])/1000
    deep = (z>=1700)&(z<2500)
    s,u,v = observed('smean2')
    h = kernels('sh08',tuple(R-1000*s))[1]
    total = g.p.geoid(x)
    goal = band(h,u+v,1700,2500)
    end = total+goal-band(g.p,x,1700,2500)
    obs = OBS['chambat']
    grad = (2*obs-total-end)*((L>=2)&(L<=8))/prod(obs,obs)
    cells,area = region(180)
    lon = np.arange(g.n*2)*180/g.n
    lat = 90-(np.arange(g.n)+.5)*180/g.n
    tile = np.floor((lat[:,None]+90)/30)*6+np.floor(lon/60)
    kernel = g.p.geoid_kernels()[0]
    f = np.zeros((*g.shape,4))
    for j,box in enumerate((19,23)):
        f[...,j] = deep[:,None,None]*(tile==box)
        value = 0.
        for i in np.flatnonzero(deep):
            w = -grad*kernel[L,i]
            # Project the masked residual gradient back to the native
            # grid, including the removed mean at every radius.
            mask = synth(w,180)*(cells==box)*area/(4*np.pi)
            a = ducc0.sht.adjoint_synthesis_2d(map=mask[None],spin=0,lmax=31,geometry='GL',nthreads=1)[0]
            a[0] = 0.
            y = native(a,g.n,31)
            f[i,:,:,2+j] = g.factor[i]*(y-(g.area*y).sum()/(4*np.pi))
            value += (synth(x[i],180)*mask).sum()
        np.testing.assert_allclose((f[...,2+j]*c*g.volume).sum(),value,atol=1.e-10,rtol=0)
    return f


def run(code):
    dest = OUT/f'{code}-control'
    exp = Pair(code,48,1,24)
    g,e,d = exp.g,exp.e,exp.d
    c = np.zeros(g.shape)
    tape = np.empty((250,*g.shape))
    def flow(c,t):
        q = g.flow(g.thermal(c,24)+g.incoming(e,t+1,24))
        vol,heat = base.injection(g,e,t,1.)
        for a,b in zip(q,exp.ex.flux(vol)):
            a += b
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        return q,max(1,int(np.ceil(cfl/.45))),heat
    for t in range(249,-1,-1):
        tape[t] = c
        q,sub,heat = flow(c,t)
        h = 1./sub
        for i in range(sub):
            transport(c,g.volume,q,h)
            c[g.layer] += heat*h/g.volume[g.layer]
        g.conduct(c,1.)
    with np.load(dest/'final.npz') as f:
        np.testing.assert_array_equal(c,f['c'])
        target = weights(g,f['full'],c)
    check = (target*(c*g.volume)[...,None]).sum((0,1,2))
    work = np.empty_like(target)
    stack = np.empty((1,*g.shape))
    ans = np.zeros((len(e.enter),4))
    for t in range(250):
        state = tape[t].copy()
        q,sub,heat = flow(state,t)
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        h = 1./sub
        for i in range(sub):
            stack[i] = state
            transport(state,g.volume,q,h)
            state[g.layer] += heat*h/g.volume[g.layer]
        g.conduct(state,1.)
        np.testing.assert_array_equal(state,c)
        c = tape[t]
        # Diffusion is self-adjoint in the volume-weighted inner product.
        for k in range(4):
            a = np.ascontiguousarray(target[...,k])
            g.conduct(a,1.)
            target[...,k] = a
        take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
        ij = tuple(v[take] for v in e.bins)
        for i in range(sub-1,-1,-1):
            ans[take] += target[g.layer][ij]*h
            reverse(stack[i],g.volume,q,h,target,work)
            target,work = work,target
        if t%50==0:
            print(code,t,flush=True)
    assert ans[:,:2].min()>=0 and ans[:,:2].sum(1).max()<=1+1.e-10
    ans *= d['mass'][:,None]
    np.testing.assert_allclose(ans.sum(0),check,rtol=1.e-10,atol=1.e-10)
    np.savez(dest/'origin.npz',ans=ans,cross=e.cross,enter=e.enter,
             **{k:d[k] for k in ('donor','host','burial','pos','age','speed','mass')})
    print(code,check)


if __name__=='__main__':
    run(sys.argv[1])
