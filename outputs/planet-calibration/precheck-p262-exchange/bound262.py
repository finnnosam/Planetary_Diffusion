"""Bound gravity for arbitrary monotone depletions along fixed marker trajectories."""
from math import sqrt
import ducc0
from score262 import OUT,grid,inputs,mf,np,save,geoids,columns
from compare257 import cell,area


def flatten(a):
    vals = []
    for m in range(9):
        for l in range(max(2,m),9):
            x = a[mf.alm_index(l,m,31)]
            vals.extend([x.real*sqrt(2),x.imag*sqrt(2)] if m else [x.real])
    return np.array(vals)


def response(g,p,z,mass):
    # Contributions to the real degree 2-8 coefficient vector. The final
    # column is the normalized Atlantic box mean at degrees 1-31.
    j = g.index(z)
    amp = mass*g.factor[j]/g.r[j]**2
    amp *= np.minimum(1.,(2891.e3-z)/(.5*g.width))
    gain = g.k.geoid_kernels()[0]
    out = np.empty((len(z),78))
    a = np.full(len(z),1/sqrt(4*np.pi),complex)
    lon = p[:,0]-1j*p[:,1]
    k = 0
    for m in range(9):
        if m:
            a = -sqrt((2*m+1)/(2*m))*a*lon
        prev,b = 0.,a
        for l in range(m,9):
            if l>m:
                u = sqrt((4*l*l-1)/(l*l-m*m))
                v = sqrt((2*l+1)*((l-1)**2-m*m)/((2*l-3)*(l*l-m*m))) if l>m+1 else 0.
                prev,b = b,u*p[:,2]*b-v*prev
            if l>=2:
                w = amp*gain[l,j]*(sqrt(2) if m else 1.)
                out[:,k] = b.real*w
                k += 1
                if m:
                    out[:,k] = b.imag*w
                    k += 1
    assert k==77
    w = area*(cell==23)
    f = ducc0.sht.adjoint_synthesis_2d(map=(w/w.sum())[None],geometry='GL',lmax=31,spin=0)[0]
    f[0] = 0.
    deep = (z>=1700.e3)&(z<2500.e3)
    out[:,k] = deep*amp*mf.synthesis(f,31,p)/1.e6
    x = g.loads(p,z,mass)
    np.testing.assert_allclose(out.sum(0)[:77],flatten(g.k.geoid(x)),atol=1.e-7)
    np.testing.assert_allclose(out[:,k].sum(),columns(g.z/1000,x)['atl'],atol=1.e-7)
    return out


def vertices(a,group,peak):
    # A monotone 0..1 attenuation is a mixture of threshold functions.
    result = []
    for label in np.unique(group):
        ids = np.flatnonzero(group==label)
        ids = ids[np.argsort(-peak[ids])]
        # Equal depths cannot be assigned different weights.
        end = np.r_[np.diff(peak[ids])!=0,True]
        result.append(np.vstack((np.zeros(a.shape[1]),a[ids].cumsum(axis=0)[end])))
    return result


def limit(choices,current,target):
    # Minimize squared error to the target over the Minkowski sum of
    # the convex hulls. Each supporting plane bounds the global maximum
    # of variance reduction even when the iteration has not converged.
    scale = target@target
    residual = current-target
    best = 1.
    delta = np.zeros_like(target)
    for i in range(60):
        r = residual-delta
        value = 1-r@r/scale
        vertex = sum(a[np.argmax(a[:,:77]@r),:77] for a in choices)
        direction = vertex-delta
        gap = r@direction
        best = min(best,value+2*gap/scale)
        if best-value<1.e-5:
            break
        delta += np.clip(gap/(direction@direction),0.,1.)*direction
    assert value<=best+1.e-9
    return value,best


def main():
    rows = []
    for path in sorted(OUT.glob('*-*-262-9-1-2048-open.npz')):
        code,mode = path.stem.split('-')[:2]
        g = grid(9,'open')
        d = inputs(code)
        with np.load(path) as f:
            x = f['x'][0]
            current = flatten(g.k.geoid(x))
            atlas = columns(g.z/1.e3,x)['atl']
            peak = f['maximum']
            keep = (peak>=2500.e3)&(f['live']>0)
            ids = f['ids'][keep]
            p,z,mass = f['pos'][keep],f['z'][keep],d['mass'][ids]*f['live'][keep]
            peak = peak[keep]
        a = response(g,p,z,mass)
        for name,take in [('band',(z>=1700.e3)&(z<2500.e3)),('all',np.ones(len(z),bool))]:
            for years in (250,50):
                choices = vertices(a[take],d['burial'][ids[take]]//years,peak[take])
                minimum = atlas-sum(np.max(v[:,-1]) for v in choices)
                row = dict(code=code,mode=mode,region=name,years=years,atl=atlas,lowest=minimum)
                for key,ref in geoids():
                    row[key],row[key+'_upper'] = limit(choices,current,flatten(ref))
                rows.append(row)
        print(rows[-1],flush=True)
    save(OUT/'bounds.csv',rows)


if __name__=='__main__':
    main()
