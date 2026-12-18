"""Disjoint passive labels on the *same* nonlinear carrier field."""
import sys
import numpy as np
from run255 import Pair, Motion, transport, save, KEYS


def groups(d,tracked):
    iza = d['donor']==926
    far = d['donor']==902
    old = d['burial']>=125
    ancient = d['burial']>=200
    assert (iza[tracked]&ancient[tracked]).all()
    return dict(iza200=iza&ancient&~tracked,iza125=iza&old&~ancient,iza0=iza&~old,
                far125=far&old,far0=far&~old,rest125=~(iza|far)&old,rest0=~(iza|far|old))


class Labels(Motion):
    def __init__(self,g,e):
        super().__init__(g,e)
        self.masks = groups(e.d,self.group)
        np.testing.assert_array_equal(np.sum([self.group,*self.masks.values()],axis=0),1)
        self.tags = np.zeros((len(self.masks),*g.shape))
        self.entered = np.zeros(len(self.masks))
        self.export = np.zeros_like(self.entered)

    def start(self,t,c,src):
        super().start(t,c,src)
        e = self.e
        take = (e.enter>=t)&(e.enter<t+1)
        self.src = np.zeros_like(self.tags[:,0])
        for i,mask in enumerate(self.masks.values()):
            j = mask&take
            np.add.at(self.src[i],tuple(v[j] for v in e.bins),e.d['mass'][j])
            self.entered[i] += self.src[i].sum()

    def step(self,c,q,extra,h,src):
        super().step(c,q,extra,h,src)
        g = self.g
        for i in np.flatnonzero(self.entered):
            self.export[i] += sum(transport(self.tags[i],g.volume,q,h,carrier=c))
            self.tags[i,g.layer] += self.src[i]*h/g.volume[g.layer]

    def diffuse(self,c,dt):
        super().diffuse(c,dt)
        for i in np.flatnonzero(self.entered):
            self.g.conduct(self.tags[i],dt)
        np.testing.assert_allclose(self.tags.sum(0)+self.a,c,atol=1.e-11,rtol=1.e-11)

    def partition(self,dest,c):
        g = self.g
        assert self.tags.min()>=0.
        rows,fields = [],{}
        for name,a,paid,lost in zip(['tracked',*self.masks],[self.a,*self.tags],
                                     [self.paid,*self.entered],[self.lost,*self.export],strict=True):
            total = (a*g.volume).sum()
            assert abs(total+lost-paid)<1.e-10*paid
            fields[name] = g.thermal(a,31)[:-8]
            rows.append(dict(source=name,paid=paid,lost=lost,total=total))
        np.testing.assert_allclose(sum(fields.values()),g.thermal(c,31)[:-8],atol=1.e-8,rtol=1.e-11)
        np.savez(dest/'labels.npz',**fields)
        save(dest/'labels.csv',rows)


if __name__=='__main__':
    pair = Pair(sys.argv[1],48,1,12)
    for key in sys.argv[2:] or KEYS:
        pair.solve(key,Labels)
