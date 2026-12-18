"""Signed vertical and northward motion under the actual full upwind reconstruction."""
import sys
import numpy as np
from numba import njit
from track253 import Replay, masks, run, transport, R, save
from flow245 import limited


@njit(cache=True)
def accumulate(c,a,q,dt,w):
    z,y,x = q
    nz,ny,nx = c.shape
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                b = c[k,i,j]
                if b<=0 or a[k,i,j]<=0:
                    continue
                mass = a[k,i,j]*dt
                h = limited(c[k-1,i,j],b,c[k+1,i,j])/b if 0<k<nz-1 else 0.
                if z[k,i,j]<0:
                    w[0][k,i,j] += mass*(1-h)
                if z[k+1,i,j]>0:
                    w[0][k+1,i,j] += mass*(1+h)
                h = limited(c[k,i-1,j],b,c[k,i+1,j])/b if 0<i<ny-1 else 0.
                if y[k,i-1,j]<0:
                    w[1][k,i-1,j] += mass*(1-h)
                if y[k,i,j]>0:
                    w[1][k,i,j] += mass*(1+h)


class Motion:
    def __init__(self,g,e):
        self.g,self.e = g,e
        self.a = np.zeros(g.shape)
        self.group = masks(e.d)['single']
        self.total = e.d['mass'][self.group].sum()
        self.z = (R-g.r[:-8])/1000
        self.north = R/1000*np.cos((np.arange(g.n)+.5)*g.delta)
        self.rows = []
        self.paid = self.lost = 0.

    def moment(self):
        a = self.a*self.g.volume/self.total
        return np.array([a.sum((1,2))@self.z,a.sum((0,2))@self.north])

    def start(self,t,c,src):
        self.t = t
        g,e = self.g,self.e
        mask = self.group&(e.enter>=t)&(e.enter<t+1)
        self.add = np.zeros_like(src)
        np.add.at(self.add,tuple(v[mask] for v in e.bins),e.d['mass'][mask])
        self.paid += self.add.sum()
        if t>=125:
            return
        if t==124:
            self.prior = c-self.a
        self.w = (np.zeros((len(g.faces),*g.shape[1:])),np.zeros(g.shape))
        self.entry = np.array([self.add.sum()*self.z[g.layer],self.add.sum(1)@self.north])/self.total
        self.before = self.moment()
        self.parts = [g.thermal(u,g.limit) for u in (self.a,self.prior)]

    def step(self,c,q,extra,h,src):
        g = self.g
        if self.t<125:
            accumulate(c,self.a,q,h,self.w)
            transport(self.prior,g.volume,q,h,carrier=c)
            self.q,self.extra = q,extra
        if self.paid:
            self.lost += sum(transport(self.a,g.volume,q,h,carrier=c))
            self.a[g.layer] += self.add*h/g.volume[g.layer]

    def diffuse(self,c,dt):
        g = self.g
        g.conduct(c,dt)
        if self.t<125:
            g.conduct(self.prior,dt)
            self.advected = self.moment()
        if self.paid:
            g.conduct(self.a,dt)

    def finish(self,c):
        assert abs((self.a*self.g.volume).sum()+self.lost-self.paid)<1.e-10*self.total
        if self.t>=125:
            return
        g = self.g
        z,y = self.w
        z *= np.r_[self.z[0],np.diff(self.z),0.][:,None,None]/self.total
        y *= np.r_[np.diff(self.north),0.][None,:,None]/self.total

        def value(q):
            # Negative top flux removes the value of the departing cell.
            return np.array([np.vdot(z,q[0]),np.vdot(y,q[1])+np.vdot(
                self.w[0][0]/self.z[0]*self.north[:,None],q[0][0])])

        self.parts.extend([self.x-self.pending-sum(self.parts),self.pending])
        items = {key:value(g.flux(v,np.zeros_like(self.sheet))) for key,v in
                 zip(('own','prior','later','pending'),self.parts)}
        items['sheet'] = value(g.flux(np.zeros_like(self.x),self.sheet))
        items['displacement'] = value(self.extra)
        np.testing.assert_allclose(sum(items.values()),value(self.q),atol=1.e-8)
        items['entry'] = self.entry
        items['diffusion'] = self.moment()-self.advected
        delta = self.moment()-self.before
        error = abs(delta-sum(items.values()))
        assert error.max()<1.e-6,error
        for i,key in enumerate(('depth','north')):
            self.rows.append(dict(t=self.t,axis=key,delta=delta[i],error=error[i],
                                  **{k:v[i] for k,v in items.items()}))

    def save(self,dest):
        with np.load(dest/'tags.npz') as f:
            np.testing.assert_array_equal(self.a,f['tags'][0])
        save(dest/'motion.csv',self.rows)


class Trial(Replay):
    audit = True

    def ledger(self,g,e):
        self.budget = Motion(g,e)
        return self.budget

    def evaluate(self,e,c,x,t,l):
        s = super().evaluate(e,c,x,t,l)
        if 0<t<=125:
            self.budget.x,self.budget.sheet = x,s
            self.budget.pending = self.g.incoming(e,t,l)
        return s


if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],int(sys.argv[3]),detail=True,experiment=Trial(False))
