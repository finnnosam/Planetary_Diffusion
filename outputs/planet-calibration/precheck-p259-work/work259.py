"""Radial matching solution and independent volume integrals of 2 eta E:E."""
import numpy as np
from states259 import R,B,mf,D,DRHO,RHO
from profiles247 import PROFILES

G,H = mf.G,mf.ETA0
WIDTH = R*(1-PROFILES['sh08'][0][-1])
M = mf.alm_m(31)
W = np.where(M==0,1.,2.)
TW = 1.e12


def propagate(A,s):
    w,v = np.linalg.eig(A)
    return ((v*np.exp(s*w.real))@np.linalg.inv(v)).real


def operators(r,degree,profile='sh08'):
    """Basis columns are unit kg/m² sheets (660 last) and surface shear H/R.
    Unknowns are velocities and r times tractions/H just outside each jump.
    Match each pair of consecutive radii to avoid long unstable propagations.
    """
    l = degree
    q = l*(l+1.)
    frac,eta = PROFILES[profile]
    tops = np.r_[frac[1:]*R,R]
    loads = np.r_[r,B]
    nodes,j = np.unique(np.r_[mf.CMB_RADIUS_M,tops,loads],return_inverse=True)
    j = j[-len(loads):]
    n = len(nodes)
    e = eta[np.searchsorted(tops,nodes[1:])]/H
    left,right = nodes[:-1],nodes[1:]
    h = np.log(right/left)
    mat = np.eye(4*n)
    rhs = np.zeros((4*n,len(loads)+1))
    # Inner boundary has U=0 and shear=0. Outer has U=0 and specified shear.
    mat[1] = mat[-4]
    mat[2] = mat[-1]
    rhs[2,-1] = 1.
    rhs[4*j+2,np.arange(len(j))] = loads*G/H
    systems = []
    tor = [np.array([1.,0.])]
    for i,(de,dh) in enumerate(zip(e,h)):
        a = mf.system_matrix(l,de)
        b = np.array([[1.,1./de],[de*(q-2.),-2.]])
        mat[4*i+4:4*i+8,4*i:4*i+4] = -propagate(a,dh)
        tor.append(propagate(b,dh)@tor[-1])
        systems.append((a,b))
    x = np.linalg.solve(mat,rhs).reshape(n,4,-1)
    tor = np.stack(tor)/tor[-1][0]
    if l==1:
        np.testing.assert_allclose(tor[:,0],nodes/R,rtol=1.e-11)
        np.testing.assert_allclose(tor[:,1],0.,atol=1.e-11)
    # Gaussian quadrature through each constant-viscosity interval.
    # dU/dlnr = q V - 2 U. Angular integration uses int |Hess Y|²=q(q-1).
    # Group shallow dissipation by the actual outer viscosity layer.
    parts = np.zeros((2,r.size+2,r.size+2))
    swirl = np.zeros(2)
    points,weights = np.polynomial.legendre.leggauss(6)
    for i,(a,b) in enumerate(systems):
        group = int(i==n-2)
        for s,w in zip((1.+points)*h[i]/2,weights*h[i]/2):
            u,v,_,t = propagate(a,s)@x[i]
            z,f = propagate(b,s)@tor[i]
            scale = H*e[i]*left[i]*np.exp(s)*w
            # 2 times the full squared strain rate after integrating over angle.
            m = np.stack([np.sqrt(3.)*(q*v-2*u),np.sqrt(q*(q-2))*v,np.sqrt(q)*t/e[i]])
            parts[group] += scale*(m.T@m)
            swirl[group] += scale*q*((q-2)*z*z+(f/e[i])**2)
    np.testing.assert_allclose(swirl.sum(),q*R*H*tor[-1,1],rtol=1.e-9,atol=1.e-10)
    # Verify the work identity for every pair of basis functions.
    force = np.vstack((-G*loads[:,None]**2*x[j,0],q*R*H*x[-1,1]))
    scale = np.sqrt(np.outer(np.diag(force),np.diag(force)))
    residual = np.max(abs(force-parts.sum(0))/scale)
    assert residual<1.e-6,(l,residual)
    # Compression below 660, excluding the prescribed jump.
    u,v,normal,_ = x[j[-1]]
    pg = (2*e[j[-1]-1]*(q*v-2*u)-normal)*H/(B*G)
    pg[-2] += 1.
    surface = -x[-1,2]*H/(R*G)
    core = x[0,2]*H/(nodes[0]*G)
    geo = surface+core*(nodes[0]/R)**(l+2)
    geo[:-1] += (loads/R)**(l+2)
    return dict(v=x[-1,1],u=u,pg=pg,rad=x[j,0],force=force,parts=parts,swirl=swirl,
                geo=geo*(4*np.pi*mf.GRAV_CONST*R/G/(2*l+1)),height=surface/3300.,
                error=residual,tor=tor[-1,1])


def solve(op,x,cold,mode,velocity):
    """Solve for the transition mass and surface traction together."""
    if mode=='T':
        law = -DRHO/RHO*op['pg']
    elif mode=='P':
        law = 2*op['u']/op['u'][-2]
    else:
        assert mode=='open'
        law = np.zeros_like(op['u'])
    law[-2] += 1.
    rhs = (cold if mode=='T' else 0.)-law[:-2]@x
    if velocity is None:
        sheet = rhs/law[-2]
        shear = np.zeros_like(sheet)
    else:
        v = op['v']
        a = np.stack([law[-2:],v[-2:]])
        sheet,shear = np.linalg.solve(a,np.stack((rhs,velocity-v[:-2]@x)))
    return np.vstack((x,sheet,shear))


if __name__=='__main__':
    from states259 import base,L
    g = base.Thermal(48,1,L)
    for l in (1,2,8,24,31):
        op = operators(g.r,l)
        print(l,op['error'],op['tor'],op['u'][-2])
