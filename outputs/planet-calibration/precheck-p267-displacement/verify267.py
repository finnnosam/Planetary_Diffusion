"""Continuous flux and velocity checks, including displacement and source normalization."""
from area267 import LAST,np,CUT,LIMIT,R,C,mf,D
from volume267 import angular,potentials
from smooth267 import Smooth
from stream267 import L,volume


def main():
    g = Smooth()
    f,t = potentials(g)
    j = np.searchsorted(g.z,660.e3)-1
    # Include end points, boundaries between polynomial pieces, and knots.
    h = .5*np.minimum(g.ds[1:],g.ds[:-1])
    knots = g.s[1:-1]
    edges = np.unique(np.r_[0.,knots,knots-h,knots+h,volume(R-CUT)])
    edges = edges[np.r_[True,np.diff(edges)>1.e6]]
    x = (edges[1:]+edges[:-1])*.5
    dx = np.diff(edges)
    def evaluate(q):
        o,end,w,alpha = g.weights(q)
        k = np.repeat(np.arange(len(end)-1),np.diff(end))
        np.testing.assert_allclose(w.sum(0),1.,atol=1.e-14)
        radial = np.empty((len(q),len(D)))
        tangent = np.empty_like(radial)
        radial[o] = sum(w[i,:,None]*f[k+1-i] for i in range(3))
        tangent[o] = (1-alpha[:,None])*t[k]+alpha[:,None]*t[k-1]
        return radial,tangent
    # Midpoint integrates the piecewise linear derivative exactly.
    # A centered difference is exact for each quadratic piece.
    left = evaluate(x-.25*dx)[0]
    right = evaluate(x+.25*dx)[0]
    derivative = (right-left)*2/dx[:,None]
    angular_term = evaluate(x)[1]*L
    div = derivative-angular_term
    np.testing.assert_allclose(div*g.ds[j],(div[:,0]*g.ds[j])[:,None]*np.ones(len(D)),
                               atol=1.e-9,rtol=0.)
    np.testing.assert_allclose(dx@div,1.,atol=1.e-10,rtol=0.)
    assert (div[:,0]>=-1.e-10/g.ds[j]).all()
    bottom,top = evaluate(np.array([0.,volume(R-CUT)]))[0]
    np.testing.assert_allclose(bottom,0.,atol=1.e-12)
    np.testing.assert_allclose(top[0],1.,atol=1.e-12)
    # Isolate value jumps on the actual Earth's flow at either side of each join.
    with np.load(next((LAST/'control').glob('local-*.npz'))) as data:
        coeff = g.coefficients(data['x'][20])
    rng = np.random.default_rng(267)
    s = np.repeat(edges[1:-1],30)
    p = rng.normal(size=(len(s),3))
    p /= np.linalg.norm(p,axis=1)[:,None]
    a = g.velocity(coeff,p,s-1.e9)
    b = g.velocity(coeff,p,s+1.e9)
    jumps = [abs(u-v).max()/abs(u).max() for u,v in zip(a,b)]
    assert max(jumps)<1.e-6
    print('integral error',abs(dx@div-1.).max(),'relative velocity differences',jumps)
    # Test that the angular response places a positive source at a unit input.
    win = angular()
    y = np.linspace(-1.,1.,10001)
    values = np.polynomial.legendre.legval(y,win*(2*np.arange(32)+1))
    assert values.min()>-1.e-8
    print('half-maximum radius in degrees',np.rad2deg(np.arccos(y[values>values.max()/2].min())))


if __name__=='__main__':
    main()
