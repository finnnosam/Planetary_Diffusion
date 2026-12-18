"""Carry source labels and first time moment with each thermal transfer."""
import sys
import numpy as np
from flow245 import OUT, data, transport, save, RADII, R
from run245 import replay, moments
from match244 import nearest, select, PAIRS


class Labels:
    def step(self,g,e,t,dt):
        d = e.d
        if not hasattr(self,'fields'):
            earth = data('earth')
            cases = []
            for pair in PAIRS:
                _,km = nearest(d,earth,d['burial'],select(earth,pair))
                cases.append(select(d,pair)&(km<=150)&(d['burial']>=100)&(d['burial']<=124))
            self.weights = np.array([*cases,~(cases[0]|cases[1]),np.maximum(e.when,0.)])
            self.e = e
            self.fields = np.zeros((4,*g.shape))
            self.exited = np.zeros((4,2))
        take = (e.enter>=t)&(e.enter<t+dt)
        ij = tuple(v[take] for v in e.bins)
        self.source = np.zeros((4,*g.shape[1:]))
        for v,w in zip(self.source,self.weights):
            np.add.at(v,ij,w[take]*d['mass'][take]/dt)

    def move(self,g,c,q,dt):
        for j,field in enumerate(self.fields):
            self.exited[j] += transport(field,g.volume,q,dt,carrier=c)
            field[g.layer] += self.source[j]*dt/g.volume[g.layer]

    def finish(self,g,c,key):
        e = self.e
        np.testing.assert_allclose(self.fields[:3].sum(0),c,atol=1.e-10)
        assert self.fields.min()>=0.
        with np.load(OUT/(key+'.npz')) as f:
            np.testing.assert_allclose(moments(g,e,c,0,31,'partial')[0],f['x'],atol=1.e-8)
        m = (self.fields*g.volume).sum((2,3))
        initial = self.weights@(e.d['mass']*(e.enter>=0))
        np.testing.assert_allclose(initial,m.sum(1)+self.exited.sum(1),rtol=1.e-10)
        original = 660+12*e.when
        rows = []
        for tag,lo,hi in [('all',300,2850),('middle',1000,1700),('deep',1700,2850),('base',2500,2850)]:
            old = (original>=lo)&(original<hi)&(e.enter>=0)
            now = ((R-RADII)>=lo*1e3)&((R-RADII)<hi*1e3)
            for label,w in [('original',self.weights@(e.d['mass']*old)),('flow',m[:,now].sum(1))]:
                rows.append(dict(run=label,band=tag,kg=w[:3].sum(),mean_since_660=w[-1]/w[:3].sum(),
                                 farallon=w[0],izanagi=w[1],farallon_share=w[0]/initial[0],
                                 izanagi_share=w[1]/initial[1]))
        save(OUT/(key+'-labels.csv'),rows)
        print(initial,self.exited)


if __name__=='__main__':
    list(replay(sys.argv[1],'volumepartial',labels=Labels()))
