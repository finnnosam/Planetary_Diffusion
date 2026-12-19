"""Equal-volume tracer in a prescribed closed overturn, without slab injection."""
from area267 import R,C,LIMIT,CUT,Grid,OUT,mf,np,sys
from stream267 import Stream,volume
from pulse264 import J,save


def prescribed(g):
    s = volume(g.r)
    scale = .01/np.max(s*(1.-s/s[0])/g.r**2)
    coeff = np.zeros((len(s),2,528),complex)
    norm = np.sqrt(5/(4*np.pi))
    coeff[:,0,J] = scale*s*(1.-s/s[0])/g.r**2/norm
    coeff[:,1,J] = scale*(1.-2*s/s[0])*g.r/6/norm
    g.op.coefficients = lambda x:coeff


def summary(p,z,top,age):
    a = volume(R-z)/top
    b = .5*(p[:,2]+1.)
    assert (a>0).all() and (a<1.+1.e-10).all()
    relative = np.histogram2d(a,b,bins=8,range=((0,1),(0,1)))[0]*64/len(z)
    return dict(age=age,rms=np.mean((relative-1)**2)**.5,peak=abs(relative-1).max(),
                radial=np.mean(a)-.5,zonal=np.mean(3*p[:,2]**2-1)*.5)


def simulate(case,n=65536,sub=1):
    assert case in ('bins','stream','midpoint','smooth') and n>0 and sub>0
    g = Grid() if case=='bins' else Stream(midpoint=case=='midpoint')
    if case=='smooth':
        from smooth267 import Smooth
        g = Smooth()
    prescribed(g)
    top = volume(g.r[0])
    # Stratify both coordinates in every reporting cell.
    j = np.arange(n)
    a = (j+.5)/n
    mu = 2*((j*((int(n*.61803399)//2)*2+1))%n+.5)/n-1
    phi = j*np.pi*np.sqrt(2.)
    h = np.sqrt(1-mu*mu)
    p = np.column_stack([np.cos(phi)*h,np.sin(phi)*h,mu])
    z = R-np.cbrt(C**3+3*top*a)
    step = np.full(n,1./sub)
    rows = [summary(p,z,top,0)]
    for i in range(100*sub):
        p,z = g.advect(None,p,z,step)
        if (i+1)%(25*sub)==0:
            rows.append(summary(p,z,top,(i+1)/sub))
    print(case,n,sub,rows[0],rows[-1],flush=True)
    save(OUT/f'uniform-{case}-{n}-{sub}.csv',rows)


if __name__=='__main__':
    simulate(sys.argv[1],*map(int,sys.argv[2:]))
