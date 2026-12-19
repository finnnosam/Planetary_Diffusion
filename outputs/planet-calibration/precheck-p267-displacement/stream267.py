"""Divergence-free interpolation in volume per unit solid angle."""
from area267 import Grid,C,R,LIMIT,CUT,D,np,mf

L = D*(D+1.)


def volume(r):
    return (r**3-C**3)/3.


def turn(p,arc):
    angle = np.linalg.norm(arc,axis=1)[:,None]
    return np.cos(angle)*p+np.sinc(angle/np.pi)*arc


class Stream(Grid):
    def __init__(self,paired=False,midpoint=False):
        super().__init__()
        self.paired = paired
        self.midpoint = midpoint
        self.s = np.r_[volume(self.r),0.]
        self.ds = -np.diff(self.s)

    def where(self,s):
        # Linear extension to the exit over the top 25 km.
        j = (np.searchsorted(-self.s,-s)-1).clip(0,len(self.r)-1)
        t = (self.s[j]-s)/self.ds[j]
        o = np.argsort(j,kind='stable')
        end = np.r_[0,np.bincount(j,minlength=len(self.r)).cumsum()]
        return j,t,o,end

    def loads(self,p,z,m):
        if not self.paired:
            return super().loads(p,z,m)
        idx = np.flatnonzero((z>=CUT)&(m!=0.))
        j,t,o,end = self.where(volume(R-z[idx]))
        # Each force m f(z) does work against U=F/spherical_radius².
        # Scatter to both bracketing stream-function knots with the same weights.
        w = m[idx]*mf.thermo_ratio(z[idx]*.001)/(R-z[idx])**2
        out = np.zeros((len(self.r),len(D)),complex)
        for k in range(len(out)):
            a,b,c = end[max(k-1,0)],end[k],end[k+1]
            if c>a:
                i = o[a:c]
                v = np.r_[t[o[a:b]],1.-t[o[b:c]]]
                out[k] = mf.point_alm(p[idx[i]],w[i]*v,31)
        return out

    def flux(self,x):
        u = self.op.coefficients(x)[:,0]
        return np.vstack([u*self.r[:,None]**2,np.zeros_like(u[:1])])

    def coefficients(self,x):
        # F=r²U, ds/dr=r². The angular velocity is the surface
        # gradient of dF/ds divided mode by mode by l(l+1).
        f = self.flux(x)
        tangent = -np.diff(f,axis=0)/self.ds[:,None]/np.maximum(L,1.)
        tangent[:,0] = 0.
        return f,tangent

    def velocity(self,c,p,s):
        f,tangent = c
        j,t,o,end = self.where(s)
        loc = mf.fields.node_loc(p[o])
        a = np.zeros(len(s))
        b = np.empty_like(p)
        # One synthesis per knot, shared by adjacent intervals.
        for k in range(len(self.r)):
            lo,mid,hi = end[max(k-1,0)],end[k],end[k+1]
            if hi>lo:
                h = mf._synthesis(f[k],31,loc[lo:hi],1)
                a[o[lo:mid]] += h[:mid-lo]*t[o[lo:mid]]
                a[o[mid:hi]] += h[mid-lo:]*(1-t[o[mid:hi]])
            if hi>mid:
                b[o[mid:hi]] = mf._gradient(tangent[k],31,loc[mid:hi],1)
        return a,b

    def advect(self,x,pos,z,dt):
        c = self.coefficients(x)
        s = volume(R-z)
        step = dt*1.e6
        u,v = self.velocity(c,pos,s)
        if self.midpoint:
            sm = s+.5*step*u
            assert (sm>0).all()
            pm = turn(pos,v*(.5*step)[:,None])
            u,v = self.velocity(c,pm,sm)
            # Parallel transport the midpoint tangent back to the starting point.
            v -= (pm+pos)*(((v*pos).sum(1)/(1+(pm*pos).sum(1)))[:,None])
        y = s+step*u
        assert (y>0).all() and np.isfinite(y).all()
        return turn(pos,v*step[:,None]),R-np.cbrt(C**3+3*y)
