"""Conserve pending volume and thermal content when segments overlap on the shell."""
import numpy as np


class Capacity:
    def __init__(self,g,vol):
        lat = np.pi/2-(np.arange(g.n)+.5)*g.delta
        lon = np.arange(2*g.n)*g.delta
        self.xyz = np.stack([np.outer(np.cos(lat),np.cos(lon)),
                             np.outer(np.cos(lat),np.sin(lon)),
                             np.outer(np.sin(lat),np.ones_like(lon))],axis=2).reshape(-1,3)
        self.vol = np.broadcast_to(vol,g.shape[1:]).flatten()
        self.order = {}

    def spread(self,mass,volume):
        shape = mass.shape
        m,v = mass.flatten(),volume.flatten()
        cap = self.vol
        assert v.sum()<=cap.sum() and np.all((v>0)|(m==0))
        moved = np.maximum(v-cap,0.).sum()
        for i in np.flatnonzero(v>cap):
            if i not in self.order:
                # Group equal distances, including east-west and polar ties.
                cos = (self.xyz@self.xyz[i]).round(13)
                order = np.argsort(-cos)
                self.order[i] = order,cos[order]
            order,cos = self.order[i]
            excess = v[i]-cap[i]
            density = m[i]/v[i]
            v[i],m[i] = cap[i],cap[i]*density
            n = 1
            while excess>0:
                end = n+1
                while end<len(order) and cos[end]==cos[n]:
                    end += 1
                j = order[n:end]
                space = (cap[j]-v[j]).clip(min=0)
                available = space.sum()
                if available>0:
                    add = space*min(1.,excess/available)
                    v[j] += add
                    m[j] += density*add
                    excess -= min(available,excess)
                n = end
        np.testing.assert_allclose([v.sum(),m.sum()],[volume.sum(),mass.sum()],rtol=1.e-12)
        assert np.all(v<=cap*(1.+1.e-12))
        return m.reshape(shape),moved


if __name__=='__main__':
    from types import SimpleNamespace
    g = SimpleNamespace(n=8,delta=np.pi/8,shape=(1,8,16))
    test = Capacity(g,np.ones((8,1)))
    v = np.zeros((8,16))
    v[0,0] = 2.
    m,moved = test.spread(v*5.,v)
    assert moved==1.
    np.testing.assert_allclose(m[0,[15,0,1]],[2.5,5.,2.5])
    u = np.roll(v,5,axis=1)
    np.testing.assert_allclose(test.spread(u*5.,u)[0],np.roll(m,5,axis=1))
    np.testing.assert_array_equal(test.spread(m,m/5.)[0],m)
