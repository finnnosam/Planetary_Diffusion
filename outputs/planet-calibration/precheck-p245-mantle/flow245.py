"""A conservative shell transport experiment using the existing Stokes propagator."""
from pathlib import Path
import sys
import numpy as np
import ducc0
from numba import njit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p244-gravity'))
from earth244 import OUT as PREV, PATHS, R, L, mf, fields, kernels, metrics, save, rms, prod, compare_depth
from parcels244 import data, deposit, RADII, FACTORS, DIP
from budget232 import B, ETA, DEPTHS, sources, earth

OUT = PREV.parent/'earth-mantle-245'
SEC = 31557600e6
K, PARTIAL = kernels(tuple(RADII))
SHEET = mf.FlowKernels(R,[B],*ETA,31)


def response(x,s):
    """Add a transition sheet including its own gravity and boundary responses."""
    n = K.geoid(x)+SHEET.geoid(s[None])
    h = (K.surface(x)[0]+SHEET.surface(s[None])[0])/3300.
    return n,h


def potential(faces,limit):
    # F = r² u_r / (l(l+1)). The surface gradient of dF/dr divided by r
    # gives the tangential velocity. Integrate it in radius by differencing F.
    src = np.r_[RADII,B]
    f = np.zeros((len(faces),limit+1,len(src)))
    for l in range(1,limit+1):
        dec = []
        for eta in K.eta:
            vals,w = np.linalg.eig(mf.system_matrix(l,eta/mf.ETA0))
            dec.append((vals.real,w.real,np.linalg.inv(w.real)))
        def prop(a,b):
            return K._between(dec,a,b)
        top = prop(R,K.c)
        bottom = np.stack([prop(r,K.c)[0,[1,2]] for r in faces])
        for j,ri in enumerate(src):
            jump = ri*mf.G/mf.ETA0
            vc,rc = np.linalg.solve(top[np.ix_([0,3],[1,2])],-prop(R,ri)[[0,3],2]*jump)
            u = bottom@[vc,rc]
            for i in np.flatnonzero(faces>ri):
                term = prop(faces[i],ri)[0,2]
                if faces[i]==B:
                    # Match FlowKernels' order of operations at the check
                    # radius. For deep loads the terms nearly cancel at
                    # high degree, so a fused dot changes the residual.
                    u[i] = bottom[i,0]*vc+bottom[i,1]*rc+term*ri*mf.G/mf.ETA0
                else:
                    u[i] += term*jump
            f[:,l,j] = u*faces**2*SEC/(l*(l+1))
        # Check the sign and permeability against the production sheet.
        if B in faces:
            row = f[np.where(faces==B)[0][0],l]
            np.testing.assert_allclose(-2/3*row[:-1]/row[-1],PARTIAL.interface_load[l],atol=1e-10)
    return f


def synth(a,n,l):
    return ducc0.sht.synthesis_2d(alm=a[None],spin=0,lmax=l,geometry='F1',ntheta=n,nphi=2*n,nthreads=1)[0]


def adjoint(m,l):
    return ducc0.sht.adjoint_synthesis_2d(map=m[None],spin=0,lmax=l,geometry='F1',nthreads=1)[0]


class Shell:
    def __init__(self,n,refine,limit):
        self.n,self.refine,self.limit = n,refine,limit
        self.delta = np.pi/n
        theta = np.arange(n+1)*self.delta
        self.area = -np.diff(np.cos(theta))[:,None]*self.delta
        self.faces = R-np.linspace(300e3,mf.Z_EXIT_M,51*refine+1)
        self.volume = -np.diff(self.faces**3)[:,None,None]*self.area/3.
        self.sin_edge = np.sin(theta[1:-1])[None,:,None]
        self.sin_mid = np.sin(theta[:-1]+self.delta/2)[None,:,None]
        self.k = potential(np.r_[self.faces,B],limit)[:-1,mf.alm_l(limit)]
        self.layer = int(360e3/(mf.LAYER_M/refine))
        self.shape = (len(self.faces)-1,n,2*n)

    def loads(self,mass,l):
        raw = mass.reshape(51,self.refine,self.n,2*self.n).sum(1) if self.refine>1 else mass
        x = np.stack([adjoint(v,l) for v in raw])*(FACTORS/RADII**2)[:,None]
        return x,raw

    def phase(self,raw,l):
        # Local density excess in the two adjacent load layers, including
        # the incoming upper parcels. Integrate the measured slope in T.
        cold = 0.
        for j,w in ((6,.3),(7,.7)):
            a = mf.ALPHA_GDH1*mf.alpha_ratio((R-RADII[j])/1e3)
            dv = ((RADII[j]+25e3)**3-(RADII[j]-25e3)**3)/3*self.area
            cold += w*raw[j]*FACTORS[j]/(4000*a*dv)
        d = np.minimum(cold,350.)
        pressure = 2e6*d*(1-d/700)
        s = adjoint(-212*pressure/(4000*mf.G)*self.area,l)
        s[0] = 0.
        return s

    def sheet(self,x,raw,mode,l):
        if mode=='open':
            return np.zeros_like(x[0])
        if mode=='phase':
            return self.phase(raw,l)
        assert mode=='partial'
        return (PARTIAL.interface_load[mf.alm_l(l)].T*x).sum(0)

    def flux(self,x,s):
        p = np.einsum('ijk,kj->ij',self.k,np.vstack((x,s)))
        return self.faces_from_potential(np.stack([synth(a,self.n,self.limit) for a in p]))

    def faces_from_potential(self,f):
        # Integrated m³/Myr. The same directed edge appears with opposite
        # signs in adjacent cells. No polar cap leakage or degree-zero flow.
        east = (np.roll(f,-1,axis=2)-f)/self.sin_mid
        south = np.zeros_like(f)
        south[:,:-1] = np.diff(f,axis=1)*self.sin_edge
        down = east-np.roll(east,1,axis=2)+south
        down[:,1:] -= south[:,:-1]
        return down,-np.diff(south,axis=0),-np.diff(east,axis=0)

    def bin(self,xyz):
        i = np.minimum((np.arccos(np.clip(xyz[:,2],-1,1))/self.delta).astype(int),self.n-1)
        j = np.floor(np.arctan2(xyz[:,1],xyz[:,0])/self.delta+.5).astype(int)%(2*self.n)
        return i,j


@njit(cache=True)
def check(q,v,layer=-1,source=None):
    z,y,x = q
    peak = defect = cfl = 0.
    for k in range(len(x)):
        for i in range(x.shape[1]):
            for j in range(x.shape[2]):
                a,b,c,d,e,f = z[k+1,i,j],-z[k,i,j],y[k,i,j],-y[k,i-1,j],x[k,i,j],-x[k,i,j-1]
                out = max(0.,a)+max(0.,b)+max(0.,c)+max(0.,d)+max(0.,e)+max(0.,f)
                peak = max(peak,out)
                injection = source[i,j] if source is not None and k==layer else 0.
                defect = max(defect,abs(a+b+c+d+e+f-injection))
                cfl = max(cfl,out/v[k,i,0])
    return cfl,defect/max(peak,1.)


@njit(inline='always')
def limited(a,b,c,scheme=0):
    u,v = b-a,c-b
    if u*v<=0.:
        return 0.
    # Pass 272. Half the slope, bounded by both adjacent differences.
    if scheme==1:  # monotonized central
        return np.copysign(min(.25*abs(u+v),abs(u),abs(v)),u)
    if scheme==2:  # Superbee
        return np.copysign(max(min(abs(u),.5*abs(v)),min(.5*abs(u),abs(v))),u)
    return .5*(u if abs(u)<abs(v) else v)


@njit(cache=True)
def transport(c,volume,q,dt,ambient=0.,carrier=None,scheme=0):
    # Piecewise-linear upwind reconstruction, zero slope at open boundaries.
    # Accumulate all transfers from the same old state before updating.
    z,y,x = q
    # A passive label follows each transfer in its donor's proportion.
    field = c if carrier is None else carrier
    delta = np.zeros_like(c)
    upper = lower = 0.
    nz,ny,nx = c.shape
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                b = c[k,i,j]
                base = field[k,i,j]
                fraction = 1. if carrier is None else (b/base if base>0 else 0.)
                h = limited(field[k,i,j-1],base,field[k,i,(j+1)%nx],scheme)*fraction
                if x[k,i,j]>0:
                    a = x[k,i,j]*(b+h)
                    delta[k,i,j] -= a
                    delta[k,i,(j+1)%nx] += a
                if x[k,i,j-1]<0:
                    a = x[k,i,j-1]*(b-h)
                    delta[k,i,j] += a
                    delta[k,i,j-1] -= a
                h = limited(field[k,i-1,j],base,field[k,i+1,j],scheme)*fraction if 0<i<ny-1 else 0.
                if y[k,i,j]>0:
                    a = y[k,i,j]*(b+h)
                    delta[k,i,j] -= a
                    delta[k,i+1,j] += a
                if y[k,i-1,j]<0:
                    a = y[k,i-1,j]*(b-h)
                    delta[k,i,j] += a
                    delta[k,i-1,j] -= a
                h = limited(field[k-1,i,j],base,field[k+1,i,j],scheme)*fraction if 0<k<nz-1 else 0.
                if k==nz-1:
                    a = z[k+1,i,j]*(b if z[k+1,i,j]>0 else ambient)
                    delta[k,i,j] -= a
                    lower += a
                elif z[k+1,i,j]>0:
                    a = z[k+1,i,j]*(b+h)
                    delta[k,i,j] -= a
                    delta[k+1,i,j] += a
                if k==0:
                    a = z[0,i,j]*(b if z[0,i,j]<0 else ambient)
                    delta[k,i,j] += a
                    upper -= a
                elif z[k,i,j]<0:
                    a = z[k,i,j]*(b-h)
                    delta[k,i,j] += a
                    delta[k-1,i,j] -= a
    for k in range(nz):
        for i in range(ny):
            for j in range(nx):
                c[k,i,j] += delta[k,i,j]*dt/volume[k,i,0]
    return upper*dt,lower*dt
