"""Compare advection of the same signed inventory, with no stochastic increments."""
from history268 import OUT,np,sys,supply,file,R,Smooth,save
from stream267 import volume,turn,C


def midpoint(g,p,z,m,moving,dt):
    # All mobile markers take the same step. Recompute buoyancy at predicted
    # midpoint positions while keeping the attached markers stationary.
    a,b = p[moving],z[moving]
    step = dt*1.e6
    s = volume(R-b)
    u,v = g.velocity(g.coefficients(g.loads(p,z,m)),a,s)
    mid = turn(a,.5*step*v)
    sm = s+.5*step*u
    assert sm.min()>0.
    p[moving] = mid
    z[moving] = R-np.cbrt(C**3+3*sm)
    u,v = g.velocity(g.coefficients(g.loads(p,z,m)),mid,sm)
    v -= (mid+a)*(((v*a).sum(1)/(1+(mid*a).sum(1)))[:,None])
    p[moving] = turn(a,step*v)
    assert (s+step*u).min()>0.
    z[moving] = R-np.cbrt(C**3+3*(s+step*u))


def test(code):
    g = Smooth()
    d = supply(code,500)
    with np.load(file(code,'smooth')) as f:
        p = np.concatenate((f['pos'],f['hp']))
        z = np.r_[f['z'],f['hz']]
        m = np.r_[f['live']*d['mass'][f['ids']],-f['hm']]
        moving = np.r_[f['maximum']>0,np.ones(len(f['hm']),bool)]
        x = f['x'][0]
    np.testing.assert_allclose(g.loads(p,z,m),x,rtol=1.e-9,atol=1.e-5)
    assert np.all(z[~moving]<=660.e3)
    w = abs(m[moving])
    def solve(mode,n):
        a,b = p.copy(),z.copy()
        dt = np.full(len(w),1./n)
        for j in range(n):
            if mode=='coupled':
                midpoint(g,a,b,m,moving,1./n)
            else:
                field = x if mode=='frozen' or j==0 else g.loads(a,b,m)
                a[moving],b[moving] = g.advect(field,a[moving],b[moving],dt)
        return a[moving]*(R-b[moving,None])
    rows = []
    def diff(a,b):
        return np.sqrt(np.average(((a-b)**2).sum(1),weights=w))
    for mode in ('coupled','frozen','updated'):
        for n in ([16,8,4,2,1] if mode=='coupled' else [8,4,2,1]):
            y = solve(mode,n)
            if n==16:
                reference = y
            if n==8 and mode=='frozen':
                frozen = y
            row = dict(code=code,mode=mode,steps=n,
                       change=diff(y,prev) if n<8 or (n==8 and mode=='coupled') else '',
                       frozen=diff(y,frozen) if mode=='frozen' else '',
                       reference=diff(y,reference),
                       travel=diff(y,p[moving]*(R-z[moving,None])))
            print(row,flush=True)
            rows.append(row)
            prev = y
    save(OUT/(code+'-local.csv'),rows)


if __name__=='__main__':
    test(sys.argv[1])
