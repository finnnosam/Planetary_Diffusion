"""Paired 250 Myr Earth continuations at independently varied resolutions."""
import sys
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p254-switch'))
import run254 as base
from run254 import State, Thermal, Motion, save, read, R, endpoint, transport

OUT = base.OUT.parent/'earth-resolution-255'
OUT.mkdir(exist_ok=True)
CODES = ('local','EEE')
KEYS = ('PPP','TPP')
GRIDS = ((48,1,12),(48,1,16),(48,1,24),(64,1,16),(48,2,16),(64,1,24))


def folder(code,key,n,refine,degree):
    return OUT/f'{code}-{key}-{degree}-{n}x{52*refine}'


class Pair(base.Experiment):
    def __init__(self,code,n,refine,degree):
        # Override only the old constructor's fixed grid sizes.
        with patch.object(base,'Thermal',lambda _n,_r,l:Thermal(n,refine,l)):
            super().__init__(code,degree)

    def solve(self,key,labels=Motion):
        assert key in KEYS
        g,e = self.g,self.e
        dest = folder(self.code,key,g.n,g.refine,g.limit)
        dest.mkdir(exist_ok=True)
        with patch.object(base,'Motion',labels):
            s = State(g,e)
        m = s.motion
        for t in range(249,-1,-1):
            self.step(s,t,self.laws[key[0] if t>=125 else 'P'])
            if m.paid:
                v = (m.a*g.volume).sum((1,2))
                s.iz[-1]['sd'] = np.sqrt(v@(m.z-s.iz[-1]['depth'])**2/v.sum())
            if t%50==0:
                print(dest.name,t,flush=True)
        for k,v in [('mass',s.paid),('area',s.area)]:
            np.testing.assert_allclose(v,e.d[k][e.enter>=0].sum(),rtol=1.e-11)
        np.testing.assert_allclose([s.admitted,m.paid],[self.supply,m.total],rtol=1.e-12)
        x = g.thermal(s.c,31)+g.incoming(e,0,31)
        y = endpoint(g,x,'partial')
        if g.n==48 and g.refine==1 and g.limit in (8,12):
            prior = base.OUT/f'{self.code}-{key}-{g.limit}-1'
            with np.load(prior/'final.npz') as f:
                for k,v in dict(x=x,y=y,a=s.a,r=g.r).items():
                    np.testing.assert_array_equal(v,f[k])
            with np.load(prior/'weights.npz') as f:
                np.testing.assert_array_equal(s.dual,f['u'])
                np.testing.assert_array_equal(s.potential,f['v'])
        if labels is not Motion:
            m.partition(dest,s.c)
        for name,rows in [('steps',s.steps),('checks',s.log),('track',s.iz),('motion',m.rows)]:
            save(dest/(name+'.csv'),rows)
        np.savez(dest/'weights.npz',u=np.asarray(s.dual)[:,0],v=s.potential,z=(R-g.faces)/1000)
        np.savez(dest/'final.npz',x=x,y=y,a=s.a,r=g.r)
        print(dest.name,'finished',s.iz[-1]['depth'],flush=True)


if __name__=='__main__':
    code,n,r,l,*keys = sys.argv[1:]
    pair = Pair(code,int(n),int(r),int(l))
    for key in keys or KEYS:
        pair.solve(key)
