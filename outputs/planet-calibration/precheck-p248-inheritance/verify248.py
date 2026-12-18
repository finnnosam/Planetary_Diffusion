"""Duality check with an arbitrary forward tag on a real 100 Ma velocity field."""
import numpy as np
from replay248 import Thermal,events,Exchange,flow,transport,path
from trace248 import reverse


def main():
    g = Thermal()
    c = np.load(path('local','empty')/'states.npy',mmap_mode='r')[100].copy()
    q,sub,_,_ = flow(g,events('local','empty',g),Exchange(g),c,100)
    rng = np.random.default_rng(248)
    start = c*rng.random(c.shape)
    tag = start.copy()
    end = rng.normal(size=(*c.shape,3))
    transport(tag,g.volume,q,1./sub,carrier=c)
    g.conduct(tag,1.)
    direct = ((tag*g.volume)[...,None]*end).sum((0,1,2))
    for i in range(3):
        v = np.ascontiguousarray(end[...,i])
        g.conduct(v,1.)
        end[...,i] = v
    back = np.empty_like(end)
    reverse(c,g.volume,q,1./sub,end,back)
    value = ((start*g.volume)[...,None]*back).sum((0,1,2))
    np.testing.assert_allclose(value,direct,rtol=1.e-10)
    print('Maximum relative duality error',abs(value/direct-1).max())


if __name__=='__main__':
    main()
