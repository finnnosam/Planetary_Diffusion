"""Back-project the circulation felt by old Izanagi to later source events."""
import sys
import numpy as np
from motion253 import Trial, Motion, run, transport, save
from trace248 import reverse
from flow245 import adjoint, synth, check
from run249 import injection
from pressure253 import read


def kernel(g,h):
    # h acts on the radial potential. Transpose harmonic synthesis and
    # the radial propagator before reversing the cell mass transform.
    u = np.stack([adjoint(a,g.limit) for a in h])
    p = np.einsum('ijk,ij->kj',g.k,u)[:len(g.factor)-8]
    w = np.stack([synth(a,g.n,g.limit) for a in p])
    w -= (w*g.area).sum((1,2))[:,None,None]/(4*np.pi)
    return w*g.factor[:-8,None,None]


def force(g,z,y,north,top):
    # The horizontal Laplacian is symmetric on integrated face weights.
    # South flux is the negative radial difference of tangential gradients.
    down = g.faces_from_potential(z)[0]
    a = np.zeros_like(z)
    a[0] = z[0]*north[:,None]/top
    a = g.faces_from_potential(a)[0]
    grad = np.zeros_like(z)
    grad[:-1] += y
    grad[1:] -= y
    edge = grad[:,:-1]*g.sin_edge
    a[:,:-1] -= edge
    a[:,1:] += edge
    return np.stack([kernel(g,h) for h in (down,a)],axis=-1)


class Attribution(Motion):
    def __init__(self,g,e):
        super().__init__(g,e)
        self.tape = np.empty((125,*g.shape))
        self.fields = {}
        self.weights = {}

    def start(self,t,c,src):
        super().start(t,c,src)
        if t<125:
            self.tape[t] = c

    def finish(self,c):
        super().finish(c)
        if self.t<125:
            self.fields[self.t] = (self.x,self.sheet)
        if self.t<75:
            z,y = self.w
            self.weights[self.t] = force(self.g,z,y,self.north,self.z[0])

    def save(self,dest):
        g,e = self.g,self.e
        from run251 import Exchange
        ex = Exchange(g)
        f = np.zeros((*g.shape,2))
        buf = np.empty_like(f)
        ans = np.zeros((len(e.enter),2))
        stack = np.empty((1,*g.shape))
        for t,c in enumerate(self.tape):
            q = g.flux(*self.fields[t])
            vol,heat = injection(g,e,t,1.)
            for v,w in zip(q,ex.flux(vol)):
                v += w
            cfl,err = check(q,g.volume,g.layer,vol)
            assert err<1.e-10
            sub = max(1,int(np.ceil(cfl/.45)))
            if sub>len(stack):
                stack = np.empty((sub,*g.shape))
            for i in range(sub):
                stack[i] = c
                transport(c,g.volume,q,1./sub)
                c[g.layer] += heat*(1./sub)/g.volume[g.layer]
            for j in range(2):
                a = np.ascontiguousarray(f[...,j])
                g.conduct(a,1.)
                f[...,j] = a
            take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
            ij = tuple(v[take] for v in e.bins)
            for i in range(sub-1,-1,-1):
                ans[take] += f[g.layer][ij]/sub
                reverse(stack[i],g.volume,q,1./sub,f,buf)
                f,buf = buf,f
            # Force uses the start-of-step state, before this year's admissions.
            if t<75:
                f += self.weights.pop(t)
        ans *= e.d['mass'][:,None]
        # The motion budget assigns the whole target to "own", even
        # for the few old parcels that arrive in the last 125 Myr.
        print('late self contribution',ans[self.group].sum(0))
        ans[self.group] = 0.
        rows = read(dest/'motion.csv')
        expected = [sum(float(r['later']) for r in rows if r['axis']==key and int(r['t'])<75)
                    for key in ('depth','north')]
        print(dest.name,'attributed',ans.sum(0),expected)
        np.testing.assert_allclose(ans.sum(0),expected,rtol=0.,atol=1.e-6)
        np.savez(dest/'drivers.npz',ans=ans)


class Source(Trial):
    def ledger(self,g,e):
        self.budget = Attribution(g,e)
        return self.budget


def check_kernel():
    from pressure253 import Thermal
    g = Thermal()
    rng = np.random.default_rng(253)
    c = rng.random(g.shape)
    x = g.thermal(c,g.limit)
    u,v,_ = g.flux(x,x[0]*0.)
    z = rng.normal(size=u.shape)
    y = rng.normal(size=v.shape)
    north = rng.normal(size=g.n)
    wanted = [np.vdot(u,z),np.vdot(v,y)+np.vdot(u[0],z[0]*north[:,None])]
    got = (force(g,z,y,north,1.)*(c*g.volume)[...,None]).sum((0,1,2))
    np.testing.assert_allclose(got,wanted,rtol=1.e-10)
    print('relative errors',abs(got/wanted-1.))


if __name__=='__main__':
    if len(sys.argv)==1:
        check_kernel()
    else:
        run(sys.argv[1],sys.argv[2],int(sys.argv[3]),detail=True,experiment=Source(False))
