"""Fixed-load stress attribution. Integrate the mean perturbation exactly in angle."""
from itertools import permutations
from unittest.mock import patch
import numpy as np
from weak246 import OUT, L, save, metrics, rms, OBS
from run246 import Viscous, tag


def exact(solver,x,d):
    # Orthogonality eliminates every cross-mode angular product for a radial
    # viscosity. Spin 2 vanishes identically at degree one.
    def perturb(z,weights):
        a = solver.strain(z)*d[None,:,None]
        out = np.empty((solver.ndof+2,len(solver.modes.l)))
        for i,p,_ in solver.groups:
            out[:,i] = (p['stress'].transpose(0,2,1)@a[:,:,i]).sum(0)
        return out
    with patch.object(solver,'perturb',perturb):
        return solver.solve(x,np.broadcast_to(d[:,None,None],(len(d),solver.n,solver.n*2)))


def main():
    g = Viscous(48,1,8,100,'mean',16,1)
    s = g.solver
    z = s.depth
    edges = [660,1000,1700,2500,2850]
    index = np.searchsorted(edges,z)-1
    use = L<=8
    scores,results = [],[]
    for name in ('continuity','local','earth'):
        for mode in ('mean','lateral'):
            with np.load(OUT/tag(name,mode=mode)/'final.npz') as f:
                x,h,n,g.c = f['x'][:,use],f['h'],f['n'],f['concentration']
            g.mode = 'mean'
            mean = g.viscosity()
            d = mean[:,0,0]
            g.mode = 'lateral'
            lateral = g.viscosity()
            np.testing.assert_allclose(d,(lateral*s.area[None,:,None]).sum((1,2))/(4*np.pi))
            def score(a,kind):
                u,v = n.copy(),h.copy()
                u[use],v[use] = a['n'],a['h']
                if kind==mode:
                    np.testing.assert_allclose(u,n,atol=1.e-10)
                    np.testing.assert_allclose(v,h,atol=1.e-10)
                scores.append(dict(source=name,field=mode,stress=kind,**metrics(u,v)))
            for kind,delta in [('flow',None),('mean',mean),('lateral',lateral)]:
                score(s.solve(x,delta),kind)
            values = []
            for j in range(16):
                a = exact(s,x,d*((j>>index)&1))
                if j==15:
                    score(a,'exact')
                v = n.copy()
                v[use] = a['n']
                values.append([1-(rms(v-o)/rms(o))**2 for o in OBS.values()])
            values = np.array(values)
            # Average over all insertion orders so interactions are shared.
            contrib = np.zeros((4,len(OBS)))
            for order in permutations(range(4)):
                j = 0
                for b in order:
                    k = j|(1<<b)
                    contrib[b] += (values[k]-values[j])/24
                    j = k
            np.testing.assert_allclose(contrib.sum(0),values[-1]-values[0],atol=1.e-12)
            for i,row in enumerate(contrib):
                results.append(dict(source=name,field=mode,top=edges[i],bottom=edges[i+1],
                                    peak=1+d[index==i].max(),**dict(zip(OBS,row))))
    save(OUT/'fixed.csv',scores)
    save(OUT/'depth.csv',results)


if __name__=='__main__':
    main()
