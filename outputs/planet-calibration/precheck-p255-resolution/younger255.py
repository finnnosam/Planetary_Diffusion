"""Resolve post-125 Ma Izanagi by age in a second, higher-degree replay."""
import sys
import numpy as np
from run255 import Pair, folder, transport, base


class Young:
    def __init__(self,g,e):
        d = e.d
        self.g,self.e = g,e
        self.tags = np.zeros((3,*g.shape))
        self.net = np.zeros(3)
        self.active = np.zeros(3,bool)
        self.masks = [(d['donor']==926)&(d['burial']>=lo)&(d['burial']<hi)
                      for lo,hi in ((100,125),(75,100),(0,75))]

    def start(self,t):
        self.src = np.zeros_like(self.tags[:,0])
        e = self.e
        for i,mask in enumerate(self.masks):
            j = mask&(e.enter>=t)&(e.enter<t+1)
            if j.any():
                self.active[i] = True
                np.add.at(self.src[i],tuple(v[j] for v in e.bins),e.d['mass'][j])
                self.net[i] += self.src[i].sum()

    def step(self,c,q,h):
        for i in np.flatnonzero(self.active):
            self.net[i] -= sum(transport(self.tags[i],self.g.volume,q,h,carrier=c))
            self.tags[i,self.g.layer] += self.src[i]*h/self.g.volume[self.g.layer]

    def diffuse(self,c,dt):
        self.g.conduct(c,dt)
        for i in np.flatnonzero(self.active):
            self.g.conduct(self.tags[i],dt)

    def finish(self,c):
        assert self.tags.min()>=0. and (self.tags.sum(0)-c).max()<1.e-10
        np.testing.assert_allclose((self.tags*self.g.volume).sum((1,2,3)),self.net,rtol=1.e-10)


def run(code,key):
    exp = Pair(code,48,1,24)
    g,e = exp.g,exp.e
    dest = folder(code,key,48,1,24)
    c = np.zeros(g.shape)
    labels = Young(g,e)
    for t in range(249,-1,-1):
        x = g.thermal(c,24)+g.incoming(e,t+1,24)
        law = exp.laws[key[0] if t>=125 else 'P']
        q = g.flux(x,law.evaluate(e,c,x,t+1,24))
        vol,heat = base.injection(g,e,t,1.)
        for v,w in zip(q,exp.ex.flux(vol)):
            v += w
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        labels.start(t)
        for _ in range(sub):
            labels.step(c,q,h)
            transport(c,g.volume,q,h)
            c[g.layer] += heat*h/g.volume[g.layer]
        labels.diffuse(c,1.)
    labels.finish(c)
    full = g.thermal(c,31)+g.incoming(e,0,31)
    with np.load(dest/'final.npz') as f:
        np.testing.assert_array_equal(full,f['x'])
    np.savez(dest/'young.npz',**{name:g.thermal(a,31)[:-8] for name,a in
                               zip(('100_124','75_99','0_74'),labels.tags,strict=True)})


if __name__=='__main__':
    run(*sys.argv[1:])
