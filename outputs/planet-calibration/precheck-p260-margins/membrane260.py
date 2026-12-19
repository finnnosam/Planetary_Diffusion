"""Weak form of a viscous surface layer coupled to a radial Stokes interior."""
from functools import lru_cache
import ducc0
from numba import njit
from run260 import np,R,mf,PROFILES,B
from work259 import WIDTH,H,G,TW,propagate,solve,DRHO,RHO
from audit259 import basis,D,UNIT

K = np.diff(PROFILES['sh08'][1][-2:])[0]*WIDTH/(H*R)
scale = H*R/TW


@njit
def distance(nbr,length,labels):
    # Distance to the first crossing, halfway along a graph edge.
    d = np.full(len(labels),300.e3)
    for i in range(len(d)):
        for k,j in enumerate(nbr[i]):
            if j>=0 and labels[i]!=labels[j]:
                d[i] = min(d[i],length[i,k]/2)
    change = True
    while change:
        change = False
        for i in range(len(d)):
            for k,j in enumerate(nbr[i]):
                if j>=0 and d[j]+length[i,k]<d[i]:
                    change = True
                    d[i] = d[j]+length[i,k]
    return d


def margin(g,labels,n):
    z = np.polynomial.legendre.leggauss(n)[0][::-1,None]
    a = np.arange(2*n)*np.pi/n
    h = np.sqrt(1-z*z)
    p = np.stack(np.broadcast_arrays(h*np.cos(a),h*np.sin(a),z),axis=-1)
    ids = mf.fields.nearest_nodes(g,p.reshape(-1,3))
    return distance(g.nbr,g.dist,labels)[ids].reshape(n,2*n)*.001


def step(matrix,state):
    y = matrix@state
    return np.vstack((np.eye(2),y[2:]@np.linalg.inv(y[:2])))


@lru_cache(None)
def impedance(l,law='open',profile='continuation'):
    # Propagate the two-dimensional admissible subspace, re-normalizing
    # across short intervals to avoid cancellation of growing modes.
    d,e = PROFILES[profile]
    nodes = np.unique(np.r_[mf.CMB_RADIUS_M,d[1:]*R,B,R])
    q = l*(l+1.)
    below = np.eye(4)[:,[1,2]]
    tor = np.array([1.,0.])
    upper = []
    for a,b in zip(nodes[:-1],nodes[1:]):
        eta = e[np.searchsorted(d[1:]*R,b)]/H
        h = np.log(b/a)
        n = max(1,int(np.ceil(l*h/2.)))
        mat = propagate(mf.system_matrix(l,eta),h/n)
        swirl = propagate(np.array([[1.,1/eta],[eta*(q-2),-2.]]),h/n)
        for _ in range(n):
            tor = swirl@tor
            tor /= tor[0]
            if b<=B:
                below = step(mat,below)
                mid_eta = eta
            else:
                upper.append(mat)
    if law=='P':
        above = np.eye(4)[:,[1,2]]
        for m in reversed(upper):
            above = step(np.linalg.inv(m),above)
        jump = below[2:]-above[2:]
        below[2,0] += 2*(jump[0,0]-jump[0,1]*jump[1,0]/jump[1,1])
    elif law=='T':
        below[2] += DRHO/RHO*(2*mid_eta*np.array([-2.,q])-below[2])
    else:
        assert law=='open'
    for m in upper:
        below = step(m,below)
    return below[3,1],tor[1]


def check_impedance(r):
    for l,op in enumerate(basis(tuple(r),'continuation'),1):
        for law in ('open','P','T'):
            ref = solve(op,np.zeros((len(r),1)),np.zeros(1),law,np.ones(1))
            np.testing.assert_allclose(impedance(l,law),[ref[-1,0],op['tor']],rtol=1.e-8,atol=1.e-10)


class Shell:
    def __init__(self,l,n):
        self.l,self.n = l,n
        d = self.d = mf.alm_l(l)
        self.w = np.where(mf.alm_m(l)>0,2.,1.)
        q = self.q = d*(d+1.)
        self.s = np.sqrt(q*(q-2))
        self.diag = K*np.stack([q*(4*q-2),q*(q-2)])
        self.area = ducc0.sht.get_gridweights('GL',n)[:,None]/(2*n)
        self.kw = dict(lmax=l,geometry='GL',nthreads=1)

    def dot(self,a,b):
        return np.sum(self.w*(a.conj()*b).real)

    def strain(self,v):
        def synth(a,k):
            return ducc0.sht.synthesis_2d(alm=a,spin=k,ntheta=self.n,nphi=2*self.n,**self.kw)
        return synth(-v[:1]*self.q,0),synth(v*self.s,2)

    def force(self,v,weight):
        d,s = self.strain(v)
        def adj(a,k):
            return ducc0.sht.analysis_2d(map=a*weight,spin=k,**self.kw)
        tr = adj(d,0)[0]
        force = adj(s,2)*self.s
        force[0] -= 3*self.q*tr
        return force,-6*H/(R*G)*tr

    def drag(self,law):
        z = np.array([(0.,0.)]+[impedance(l,law) for l in range(1,self.l+1)]).T
        return z[:,self.d]*self.q

    def respond(self,free,law,weight):
        # No external shear. Null spin is fixed at zero.
        drag = self.drag(law)
        b = drag*free
        inv = np.zeros_like(drag)
        np.divide(1.,drag+self.diag,out=inv,where=drag>0.)
        v = np.zeros_like(b)
        r = b.copy()
        p = inv*r
        start = prev = self.dot(p,r)
        for it in range(600):
            a = drag*p+self.force(p,weight)[0]
            step = prev/self.dot(a,p)
            v += step*p
            r -= step*a
            z = inv*r
            curr = self.dot(r,z)
            if curr<start*1.e-16:
                break
            p = z+(curr/prev)*p
            prev = curr
        else:
            raise RuntimeError('surface solve did not converge')
        f,m = self.force(v,weight)
        check = f+drag*v-b
        err = np.sqrt(self.dot(inv*check,check)/start)
        assert err<1.e-7
        power = self.dot(v,f)*scale
        if np.isscalar(weight):
            np.testing.assert_allclose(v,b*inv,atol=1.e-20)
        return v,m,power,it+1,err


if __name__=='__main__':
    from audit259 import base,L
    check_impedance(base.Thermal(48,1,L).r)
    layer = Shell(31,96)
    rng = np.random.default_rng(260)
    v = rng.normal(size=(2,len(D)))+1j*rng.normal(size=(2,len(D)))
    v[:,layer.w==1] = v[:,layer.w==1].real
    f,m = layer.force(v,K)
    np.testing.assert_allclose(f,layer.diag*v,rtol=1.e-9,atol=1.e-7)
    spin = v*0
    spin[1,D==1] = 1
    np.testing.assert_array_equal(layer.force(spin,K)[0],0.)
    print('passed, K',K,'high impedance',impedance(383))
