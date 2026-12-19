"""Transpose the rounded flow response to evaluate signed contributions to motion.

A query is the dot product of angular velocity and a set of tangent weights.
Its value can be summed over source coefficients or over individual parcels.
"""
import ducc0
from history268 import np, R, Smooth
from area267 import mf, W, CUT
from stream267 import volume, L, D
from planet_tectonics.slab_transport import YEAR


def inner(x,y):
    return ((x.conj()*y).real*W).sum()


def direct(g,x,p,z,w):
    _,v = g.velocity(g.coefficients(x),p,volume(R-z))
    return (v*w).sum()


def functional(g,p,z,w):
    # Transpose of the gradient and blended angular potentials in Rounded.velocity.
    o,end,_,alpha = g.weights(volume(R-z))
    loc = mf.fields.node_loc(p[o])
    vec = np.stack([(a*w[o]).sum(1) for a in mf._tangent_basis(loc)])
    d = np.zeros((len(g.r),len(D)),complex)
    for k in range(len(g.r)):
        a,b,c = end[k:k+3]
        if a==c:
            continue
        weights = np.r_[1-alpha[a:b],alpha[b:c]]
        d[k] = ducc0.sht.experimental.adjoint_synthesis_general(
            map=vec[:,a:c]*weights,spin=1,lmax=31,loc=loc[a:c],epsilon=1.e-10,nthreads=1)[0]
    # Tangential potential is the slope of r²U in volume divided by l(l+1).
    # The gradient synthesis already multiplies by sqrt(l(l+1)).
    d /= g.ds[:,None]*np.sqrt(np.maximum(1.,L))
    d[1:] -= d[:-1].copy()
    d *= g.r[:,None]**2*YEAR
    result = np.zeros_like(d)
    for l in range(1,32):
        result[:,D==l] = g.op.response[l,:,0,:].T@d[:,D==l]
    return result


def parcels(g,f,p,z,m):
    # Transpose of Rounded.loads. The core has no independent load.
    idx = np.flatnonzero((z>=CUT)&(m!=0.))
    o,end,w,_ = g.weights(volume(R-z[idx]))
    i = idx[o]
    loc = mf.fields.node_loc(p[i])
    out = np.zeros(len(m))
    for k in np.flatnonzero(np.any(f,axis=1)):
        a,b,c,d = end[max(k-1,0)],end[k],end[k+1],end[k+2]
        if d>a:
            weights = np.r_[w[0,a:b],w[1,b:c],w[2,c:d]]
            out[i[a:d]] += weights*mf._synthesis(f[k],31,loc[a:d],1)
    out[i] *= m[i]*mf.thermo_ratio(z[i]*.001)/(R-z[i])**2
    return out


def test():
    rng = np.random.default_rng(268)
    g = Smooth()
    n = 4096
    p = rng.normal(size=(2,n,3))
    p /= np.linalg.norm(p,axis=2)[:,:,None]
    z = rng.uniform(250.e3,2891.e3,size=(2,n))
    z[:,0:3] = [300.e3,660.e3,2891.e3]
    m = rng.normal(size=n)*1.e17
    x = g.loads(p[0],z[0],m)
    w = rng.normal(size=(n,3))*1.e10
    f = functional(g,p[1],z[1],w)
    for label,mask in [('all',True),('middle',((g.z>=650.e3)&(g.z<1700.e3))[:,None]),
                       ('long',(D>=2)&(D<=8))]:
        observed = direct(g,x*mask,p[1],z[1],w)
        modal = inner(f*mask,x)
        each = parcels(g,f*mask,p[0],z[0],m)
        np.testing.assert_allclose([modal,each.sum()],observed,atol=1.e-7,rtol=1.e-9)
        first = g.loads(p[0,:50],z[0,:50],m[:50])
        np.testing.assert_allclose(each[:50].sum(),inner(f*mask,first),atol=1.e-7)
        print(label,observed,modal,each.sum())


if __name__=='__main__':
    test()
