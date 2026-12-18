"""Reverse passive mass transfers, retaining the source of each deep harmonic."""
import sys
import numpy as np
from numba import njit
from replay248 import (R, mf, L, path, events, Thermal, Exchange, flow, transport, save)
from flow245 import limited, synth

DEG = (2,4)
M = mf.alm_m(31)
IND = np.flatnonzero(np.isin(L,DEG))
ORDER = np.r_[IND,IND[M[IND]>0]]
SCALE = np.r_[np.where(M[IND]>0,1/np.sqrt(2),1.),np.full((M[IND]>0).sum(),1j/np.sqrt(2))]
COEF = L[ORDER]


@njit(cache=True)
def reverse(c,vol,q,dt,f,out):
    # f is value per unit transported mass. Hold the original slopes and
    # donor fractions fixed, exactly as for the forward passive cohorts.
    z,y,x = q
    nz,ny,nx = c.shape
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                b = c[k,i,j]
                if b<=0.:
                    for p in range(f.shape[-1]):
                        out[k,i,j,p] = 0.
                    continue
                dtv = dt/vol[k,i,0]
                jp = (j+1)%nx
                hx = limited(c[k,i,j-1],b,c[k,i,jp])/b
                hy = limited(c[k,i-1,j],b,c[k,i+1,j])/b if 0<i<ny-1 else 0.
                hz = limited(c[k-1,i,j],b,c[k+1,i,j])/b if 0<k<nz-1 else 0.
                east = max(x[k,i,j],0.)*(1+hx)*dtv
                west = max(-x[k,i,j-1],0.)*(1-hx)*dtv
                south = max(y[k,i,j],0.)*(1+hy)*dtv
                north = max(-y[k,i-1,j],0.)*(1-hy)*dtv
                down = max(z[k+1,i,j],0.)*(1+hz)*dtv
                up = max(-z[k,i,j],0.)*(1-hz)*dtv
                stay = 1.-east-west-north-south-down-up
                # Outflow at the top has zero future value. The base is closed.
                for p in range(f.shape[-1]):
                    v = stay*f[k,i,j,p]+east*f[k,i,jp,p]+west*f[k,i,j-1,p]
                    if i>0:
                        v += north*f[k,i-1,j,p]
                    if i<ny-1:
                        v += south*f[k,i+1,j,p]
                    if k>0:
                        v += up*f[k-1,i,j,p]
                    if k<nz-1:
                        v += down*f[k+1,i,j,p]
                    out[k,i,j,p] = v


def harmonics(g):
    # Real orthonormal basis: a mass at a point contributes the real
    # harmonic at that point times the radial coefficient.
    idx = np.flatnonzero(np.isin(mf.alm_l(4),DEG))
    idx = np.r_[idx,idx[mf.alm_m(4)[idx]>0]]
    arrays = []
    for j,a in zip(idx,SCALE):
        v = np.zeros(15,complex)
        v[j] = a
        u = synth(v,g.n,4)
        arrays.append(u-(g.area*u).sum()/(4*np.pi))
    return np.stack(arrays,axis=-1)


def expand(a):
    z = np.zeros((*a.shape[:-1],len(L)),complex)
    z[...,IND] = a[...,:len(IND)]*SCALE[:len(IND)]
    z[...,ORDER[len(IND):]] += a[...,len(IND):]*SCALE[len(IND):]
    return z


def target(g):
    z = (R-g.r[:-8])/1.e3
    band = (z>=1700)&(z<2500)
    k = g.p.geoid_kernels()[0][:,:-8]*g.factor[:-8]*band
    phi,theta = np.meshgrid(np.arange(2*g.n)*g.delta,(np.arange(g.n)+.5)*g.delta)
    xyz = np.stack([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),np.cos(theta)],axis=2)
    h = harmonics(g)
    f = np.empty((*g.shape,20))
    f[...,0] = band[:,None,None]
    f[...,1:3] = k[list(DEG)].T[:,None,None,:]
    f[...,3:6] = xyz*band[:,None,None,None]
    f[...,6:] = h*k[COEF].T[:,None,None,:]
    return f,h,band


def backward(g,e,states,offset,f,initial):
    ex = Exchange(g)
    buf = np.empty_like(f)
    answers = np.zeros((len(e.enter),f.shape[-1]))
    # A stack of pre-transfer fields for one Myr avoids storing 250 Myr
    # of donor slopes on disk. Diffusion is self-adjoint by volume.
    stack = np.empty((1,*g.shape))
    for step in range(len(states)):
        t = step+offset
        c = states[step].copy()
        q,sub,heat,_ = flow(g,e,ex,c,t)
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        for j in range(sub):
            stack[j] = c
            transport(c,g.volume,q,1./sub)
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        if step%25==0:
            g.conduct(c,1.)
            np.testing.assert_allclose(c,initial if step==0 else states[step-1],atol=1.e-10)
            print('Reverse',t,sub,flush=True)
        for j in range(f.shape[-1]):
            a = np.ascontiguousarray(f[...,j])
            g.conduct(a,1.)
            f[...,j] = a
        take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
        ij = tuple(v[take] for v in e.bins)
        for j in range(sub-1,-1,-1):
            answers[take] += f[g.layer][ij]/sub
            reverse(stack[j],g.volume,q,1./sub,f,buf)
            f,buf = buf,f
    return answers,f


def run(name,case):
    assert case in ('empty','aligned')
    g = Thermal()
    e = events(name,case,g)
    dest = path(name,case)
    f,h,band = target(g)
    with np.load(dest/'final.npz') as a:
        c = a['c']
        mass = (c[band]*g.volume[band]).sum()
        y = g.p.geoid(a['x']*np.r_[band,np.zeros(8,bool)][:,None])
    np.testing.assert_allclose(expand((f[...,6:]*(c*g.volume)[...,None]).sum((0,1,2)))[IND],y[IND],atol=1.e-8)
    ans,f = backward(g,e,np.load(dest/'states.npy',mmap_mode='r'),0,f,c)
    if case=='aligned':
        older = events('prior','aligned',g)
        folder = path('prior','aligned')
        with np.load(folder/'final.npz') as a:
            b,_ = backward(g,older,np.load(folder/'states.npy',mmap_mode='r'),250,f,a['c'])
        j = e.d['burial']>=250
        np.testing.assert_array_equal(e.d['mass'][j],older.d['mass'])
        ans[j] += b
    assert ans[:,0].min()>=-1.e-12 and ans[:,0].max()<1.+1.e-10
    ans *= e.d['mass'][:,None]
    np.testing.assert_allclose(ans[:,0].sum(),mass,rtol=1.e-10)
    np.testing.assert_allclose(expand(ans[:,6:].sum(0))[IND],y[IND],atol=1.e-8)
    entry = h[e.bins]*ans[:,1:3][:,(COEF==4).astype(int)]
    np.savez(dest/'trace.npz',mass=ans[:,0],xyz=ans[:,3:6],actual=ans[:,6:],entry=entry,radial=ans[:,1:3])
    print(name,case,'deep mass',mass,'max error',abs(expand(ans[:,6:].sum(0))[IND]-y[IND]).max())


if __name__=='__main__':
    run(*sys.argv[1:])
