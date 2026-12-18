"""Attribute the eastward displacement of mass still within the target band."""
import sys
import numpy as np
from numba import njit
from trace248 import reverse,limited,target
from replay248 import (Thermal,Exchange,flow,events,transport,path,save,R)
from match244 import nearest,select
from flow245 import data

TERMS = ('diffusion','pending','upper','middle','deep','base','return')


@njit(cache=True)
def carry(c,vol,q,dt,f,out,coord,parts):
    # For a transfer from i to j multiply the projected step by the
    # probability of ending in the target interval given arrival at j.
    # Vertical transfers leave this coordinate unchanged.
    z,y,x = q
    nz,ny,nx = c.shape
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                b = c[k,i,j]
                if b<=0.:
                    continue
                jp = (j+1)%nx
                ip = (i+1)%ny
                hx = limited(c[k,i,j-1],b,c[k,i,jp])/b
                hy = limited(c[k,i-1,j],b,c[k,i+1,j])/b if 0<i<ny-1 else 0.
                dtv = dt/vol[k,i,0]
                a = coord[i,j]
                east = (1+hx)*(coord[i,jp]-a)*f[k,i,jp,0] if x[k,i,j]>0 else 0.
                west = -(1-hx)*(coord[i,j-1]-a)*f[k,i,j-1,0] if x[k,i,j-1]<0 else 0.
                south = (1+hy)*(coord[ip,j]-a)*f[k,ip,j,0] if y[k,i,j]>0 else 0.
                north = -(1-hy)*(coord[i-1,j]-a)*f[k,i-1,j,0] if y[k,i-1,j]<0 else 0.
                for m in range(parts.shape[3]):
                    out[k,i,j,m+2] += dtv*(east*parts[k,i,j,m,1]+west*parts[k,i,j-1,m,1]+
                                           south*parts[k,i,j,m,0]+north*parts[k,i-1,j,m,0])


def split(g,e,c,t,q):
    x = g.thermal(c,g.limit)
    z = (R-g.r)/1e3
    fields = [g.incoming(e,t+1,g.limit)]
    for lo,hi in [(300,1000),(1000,1700),(1700,2500),(2500,3000)]:
        fields.append(x*((z>=lo)&(z<hi))[:,None])
    horizontal = np.stack([np.stack(g.flow(a)[1:],axis=-1) for a in fields],axis=-2)
    # The transport sum also contains the pressure projection for injection.
    residual = np.stack(q[1:],axis=-1)-horizontal.sum(axis=-2)
    return np.concatenate([horizontal,residual[...,None,:]],axis=-2)


def main(name):
    g = Thermal()
    e = events(name,'empty',g)
    ex = Exchange(g)
    folder = path(name,'empty')
    states = np.load(folder/'states.npy',mmap_mode='r')
    with np.load(folder/'trace.npz') as a:
        mass,xyz = a['mass'],a['xyz']
    field,_,_ = target(g)
    axis = np.array([np.sin(np.radians(65)),np.cos(np.radians(65)),0])*R/1.e3
    coord = field[np.argmax(field[:,0,0,0]),:,:,3:6]@axis
    f = np.zeros((*g.shape,len(TERMS)+1))
    f[...,0] = field[...,0]
    buf = np.empty_like(f)
    ans = np.zeros((len(e.enter),f.shape[-1]))
    stack = np.empty((1,*g.shape))
    for t in range(150):
        c = states[t].copy()
        q,sub,heat,_ = flow(g,e,ex,c,t)
        parts = split(g,e,c,t,q)
        if sub>len(stack):
            stack = np.empty((sub,*g.shape))
        for i in range(sub):
            stack[i] = c
            transport(c,g.volume,q,1./sub)
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        # E[p(next) * (coord(next) - coord(now))] across diffusion.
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
            carry(stack[i],g.volume,q,1./sub,f,buf,coord,parts)
            f,buf = buf,f
        if t%25==0:
            print(name,t,flush=True)
    d = e.d
    pair = (902,101)
    earth = data('earth')
    _,km = nearest(d,earth,d['burial'],select(earth,pair))
    ans *= d['mass'][:,None]
    rows = []
    for selection in ('all','matched'):
        for lo in (75,100,125):
            j = select(d,pair)&(d['burial']>=lo)&(d['burial']<lo+25)
            if selection=='matched':
                j &= km<=150
            denom = mass[j].sum()
            v = ans[j].sum(0)/denom
            displacement = ((xyz[j].sum(0)@axis)-(mass[j]@coord[e.bins][j]))/denom
            np.testing.assert_allclose(v[0],1.,atol=1.e-10)
            np.testing.assert_allclose(v[1:].sum(),displacement,atol=.001)
            rows.append(dict(source=name,selection=selection,lo=lo,km=displacement,
                             **dict(zip(TERMS,v[1:]))))
    save(folder/'drift.csv',rows)
    print(rows[-2])


if __name__=='__main__':
    main(sys.argv[1])
