"""Spherical heat diffusion only, with an independent first-contact calculation."""
from math import erfc
from base271 import OUT,save,np,R,UNIT
from wall262 import C,KAPPA,inject,diffuse,LIMIT
from thermal247 import diffuse as conduct

H = 100.e3
SAMPLE = (1,10,50,100,250,500)


def exact(t):
    x,w = np.polynomial.legendre.leggauss(96)
    h = (x+1)*H/2
    # Fraction of heat reaching an absorbing sphere by time t.
    hit = np.array([erfc(a/np.sqrt(4*KAPPA*t)) for a in h])*C/(C+h)
    return np.average(hit,weights=w*(C+h)**2)


def record(rows,t,label,erased,hot,mean,back,error):
    assert error<1.e-10
    rows.append(dict(year=t,method=label,absorbed=erased/UNIT,exact=exact(t),warm=hot/UNIT,
                     meanKm=mean/1.e3,reclaimed=back/UNIT,error=error))


def cells(n,rows):
    r = np.linspace(R-300.e3,C,n+1)
    dz = r[0]-r[1]
    v = -np.diff(r**3)[:,None,None]*4*np.pi/3
    x = -np.diff(np.minimum(r,C+H)**3)
    cold = UNIT*(x/x.sum())[:,None,None]/v
    hot = np.zeros_like(cold)
    k = KAPPA*r[:,None]**2*4*np.pi/dz
    sub = max(1,int(np.ceil(((k[:-1]+2*k[1:])/v[:,:,0]).max()/.9)))
    dt = 1./sub
    back = 0.
    for t in range(1,501):
        for _ in range(sub):
            loss = -conduct(cold,v,k,np.zeros(0),np.zeros(1),0.,dt)
            reclaim = 2*k[-1,0]*hot[-1,0,0]*dt
            back += reclaim
            wall = (15*UNIT*dt+reclaim-loss)/(2*k[-1,0]*dt)
            assert wall>0
            conduct(hot,v,k,np.zeros(0),np.zeros(1),wall,dt)
        if t in SAMPLE:
            erased = UNIT-(cold*v).sum()
            inventory = (hot*v).sum()
            mean = np.average((r[1:]+r[:-1])/2-C,weights=(hot*v).ravel())
            record(rows,t,str(n),erased,inventory,mean,back,abs((inventory+erased)/(15*t*UNIT)-1))


def markers(rows):
    rng = np.random.default_rng(271)
    n = 65536
    q = (np.arange(n)+.5)/n
    h = np.cbrt(C**3+q*((C+H)**3-C**3))-C
    p = np.zeros((n,3))
    p[:,2] = 1.
    z,m = LIMIT-h,np.full(n,-UNIT/n)
    back = 0.
    count = 2048
    for t in range(1,501):
        p,z,hit = diffuse(rng,p,z,np.ones(len(m)))
        reclaim = m[hit&(m>0)].sum()
        loss = -m[hit&(m<0)].sum()
        back += reclaim
        emit = 15*UNIT+reclaim-loss
        a,b = inject(rng,count,1.)
        p = np.concatenate([p[~hit],a])
        z = np.r_[z[~hit],b]
        m = np.r_[m[~hit],np.full(count,emit/count)]
        if t in SAMPLE:
            erased = UNIT+m[m<0].sum()
            inventory = m[m>0].sum()
            mean = np.average(LIMIT-z[m>0],weights=m[m>0])
            assert abs(erased/UNIT-exact(t))<.008
            record(rows,t,'marker',erased,inventory,mean,back,abs((inventory+erased)/(15*t*UNIT)-1))


if __name__=='__main__':
    rows = []
    for n in (52,104,208,416,832):
        cells(n,rows)
    markers(rows)
    save(OUT/'wall.csv',rows)
