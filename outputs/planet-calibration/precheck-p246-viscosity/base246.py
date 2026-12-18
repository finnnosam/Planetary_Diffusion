"""Sensitivity to radial quadrature and viscosity in the last 41 km."""
import numpy as np
from weak246 import OUT, TEMP, L, save, metrics, Solver, PARTIAL, rms
from run246 import tag
from stress246 import exact


def main():
    rows = []
    for aligned,extend in [(False,False),(True,False),(True,True)]:
        s = Solver(np.array([]),aligned=aligned,extend=extend)
        k = np.minimum(50,((s.depth-300)/50).astype(int))
        for name in ('continuity','local','earth'):
            with np.load(OUT/tag(name,mode='mean')/'final.npz') as f:
                x,h,n,c = f['x'],f['h'],f['n'],f['concentration']
            cold = TEMP[:,None,None]*c
            w = -np.diff(np.cos(np.linspace(0,np.pi,49)))/192
            d = (np.expm1(np.log(100)*cold/1300)*w[None,:,None]).sum((1,2))[k]
            use = L<=8
            a = exact(s,x[:,use],0*d)
            assert np.linalg.norm(a['n']-PARTIAL.geoid(x)[use])<.001*np.linalg.norm(a['n'])
            for case,delta in [('above',d*(s.depth<2500)),('base',d*(s.depth>=2500)),('full',d)]:
                a = exact(s,x[:,use],delta)
                v,u = h.copy(),n.copy()
                v[use],u[use] = a['h'],a['n']
                rows.append(dict(source=name,aligned=aligned,extend=extend,case=case,dn=rms(u-n),**metrics(u,v)))
    save(OUT/'cutoff.csv',rows)


if __name__=='__main__':
    main()
