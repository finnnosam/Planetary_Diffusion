"""Round piecewise-linear flux corners with a compact quadratic and its derivative."""
from stream267 import Stream,volume,R,CUT,D,mf,np
from volume267 import Exchange


class Rounded:
    coordinate = staticmethod(volume)

    def weights(self,s):
        # j is the nearest interior knot. The first and last intervals
        # extend linearly all the way to the open cut and impermeable wall.
        j = 1+np.searchsorted(-.5*(self.s[1:-2]+self.s[2:-1]),-s)
        delta = s-self.s[j]
        h = .5*np.minimum(self.ds[j-1],self.ds[j])
        alpha = np.clip(.5*(1+delta/h),0.,1.)
        up = (h*alpha**2+np.maximum(delta-h,0.))/self.ds[j-1]
        down = (h*(1-alpha)**2+np.maximum(-delta-h,0.))/self.ds[j]
        o = np.argsort(j,kind='stable')
        end = np.r_[0,np.bincount(j,minlength=len(self.s)+1).cumsum()]
        return o,end,np.array([down,1.-up-down,up])[:,o],alpha[o]

    def loads(self,p,z,m):
        idx = np.flatnonzero((z>=CUT)&(m!=0.))
        o,end,w,_ = self.weights(self.coordinate(R-z[idx]))
        i = idx[o]
        v = m[i]*mf.thermo_ratio(z[i]*.001)/(R-z[i])**2
        out = np.zeros((len(self.r),len(D)),complex)
        for k in range(len(out)):
            a,b,c,d = end[max(k-1,0)],end[k],end[k+1],end[k+2]
            if d>a:
                y = np.r_[w[0,a:b],w[1,b:c],w[2,c:d]]
                out[k] = mf.point_alm(p[i[a:d]],v[a:d]*y,31)
        return out

    def velocity(self,c,p,s):
        f,tangent = c
        o,end,w,alpha = self.weights(s)
        loc = mf.fields.node_loc(p[o])
        u = np.zeros_like(s)
        v = np.zeros_like(p)
        for k in range(len(self.r)):
            a,b,c,d = end[max(k-1,0)],end[k],end[k+1],end[k+2]
            if d>a:
                y = np.r_[w[0,a:b],w[1,b:c],w[2,c:d]]
                u[a:d] += mf._synthesis(f[k],31,loc[a:d],1)*y
            if d>b:
                h = mf._gradient(tangent[k],31,loc[b:d],1)
                v[b:c] += h[:c-b]*(1-alpha[b:c,None])
                v[c:d] += h[c-b:]*alpha[c:d,None]
        a,b = np.empty_like(u),np.empty_like(v)
        a[o],b[o] = u,v
        return a,b


class Smooth(Rounded,Stream):
    def __init__(self):
        super().__init__(paired=True,midpoint=True)


class SmoothExchange(Rounded,Exchange):
    def __init__(self,code,d):
        super().__init__(code,d,midpoint=True)
