"""Cell-wise volume exchange for the open, core-heated prescribed experiment."""
import time
from inventory270 import (OUT, sys, np, mf, R, CODES, areas, supply, UNIT, WALL, THICK, save)
from base269 import Smooth, D
from flow245 import Shell, check, transport, synth, adjoint
from exchange245 import Exchange, injection
from thermal247 import diffuse, KAPPA
from stream267 import volume, C, L
from run245 import Events, DIP


def interpolation(g, r):
    """Matrix of the rounded radial weights, including the zero-flux core knot."""
    o,end,w,_ = g.weights(volume(r))
    j = np.repeat(np.arange(len(end)-1),np.diff(end))
    h = np.zeros((len(r),len(g.s)))
    h[o,j+1],h[o,j],h[o,j-1] = w
    np.testing.assert_allclose(h.sum(1),1.,atol=1.e-13)
    return h


class Cells(Shell):
    def __init__(self,n,nz):
        self.n = n
        self.delta = np.pi/n
        theta = np.arange(n+1)*self.delta
        self.area = -np.diff(np.cos(theta))[:,None]*self.delta
        self.sin_edge = np.sin(theta[1:-1])[None,:,None]
        self.sin_mid = np.sin(theta[:-1]+self.delta/2)[None,:,None]
        self.faces = np.linspace(R-300.e3,C,nz+1)
        self.volume = -np.diff(self.faces**3)[:,None,None]*self.area/3.
        self.shape = nz,n,2*n
        self.layer = np.searchsorted(-self.faces,660.e3-R)-1
        self.g = Smooth()
        self.edge = interpolation(self.g,self.faces)
        r = (self.faces[1:]+self.faces[:-1])/2
        self.deposit = interpolation(self.g,r)[:,:-1].T*(mf.thermo_ratio((R-r)/1000)/r**2)
        dz = self.faces[0]-self.faces[1]
        self.radial = KAPPA*self.faces[:,None]**2*self.area.T/dz
        self.south = KAPPA*dz*self.sin_edge.ravel()
        self.east = KAPPA*dz/self.sin_mid.ravel()
        loss = self.radial[:-1]+self.radial[1:]
        loss[-1] += self.radial[-1]
        loss[:,:-1] += self.south
        loss[:,1:] += self.south
        self.steps = int(np.ceil(np.max((loss+2*self.east)/self.volume[:,:,0])/.9))
        self.base = 2*self.radial[-1,:,None]
        self.conductance = self.base.sum()*2*n

    def loads(self,c):
        mass = c*self.volume
        mass -= mass.sum((1,2))[:,None,None]*self.area/(4*np.pi)
        x = self.deposit@np.stack([adjoint(m,31) for m in mass])
        x[:,0] = 0.
        return x

    def flow(self,x):
        f = self.edge@self.g.flux(x)*1.e6/np.maximum(L,1.)
        assert abs(f[-1]).max()==0.
        return self.faces_from_potential(np.stack([synth(a,self.n,31) for a in f]))

    def conduct(self,cold,hot):
        absorbed = emitted = temp = 0.
        dt = 1./self.steps
        for _ in range(self.steps):
            want = (cold[-1]*self.base).sum()
            budget = 15*UNIT+(hot[-1]*self.base).sum()
            # For limited absorption, reduce only the cold boundary conductance.
            wall = max(budget-want,0.)/self.conductance
            ratio = budget/want if want>budget else 1.
            k = self.radial.copy()
            k[-1] *= ratio
            absorbed -= diffuse(cold,self.volume,k,self.south,self.east,0.,dt)
            emitted += diffuse(hot,self.volume,self.radial,self.south,self.east,wall,dt)
            temp += dt*wall*1500/WALL
        np.testing.assert_allclose((absorbed+emitted)/UNIT,15.,rtol=1.e-10)
        return absorbed,emitted,temp


def verify(n=32,nz=52):
    g = Cells(n,nz)
    rand = np.random.default_rng(270)
    a = np.zeros(g.shape[1:])
    a[0,0],a[-1,1],a[n//2,2] = 1.e15,2.e15,3.e15
    q = Exchange(g).flux(a)
    x = g.loads(rand.random(g.shape))
    s = g.flow(x)
    assert not s[0][-1].any()
    f = tuple(u+v for u,v in zip(q,s))
    rate,err = check(f,g.volume,g.layer,a)
    assert err<1.e-10
    dt = .45/rate
    c = np.ones(g.shape)
    transport(c,g.volume,f,dt,1.)
    c[g.layer] += dt*a/g.volume[g.layer]
    np.testing.assert_allclose(c,1.,rtol=1.e-10)
    assert np.max(abs(g.loads(c)))<1.e-6
    for initial in (0.,1000.):
        cold,hot = np.full(g.shape,initial),np.zeros(g.shape)
        before = ((cold-hot)*g.volume).sum()
        g.conduct(cold,hot)
        np.testing.assert_allclose(((cold-hot)*g.volume).sum()+15*UNIT,before,rtol=1.e-12,atol=1.e6)
        assert min(hot.min(),cold.min())>=0.
    print('uniform, heat, volume passed',n,nz,err,g.steps,flush=True)


def upper(g,e,t):
    d = e.d
    i = (e.confirm>t)&(e.when<t)&(e.rate*(d['burial']-t)>=300)
    z = e.rate[i]*(d['burial'][i]-t)*1000
    angle = (z/np.tan(DIP)/R)[:,None]
    p = np.cos(angle)*d['pos'][i]+np.sin(angle)*d['direction'][i]
    return g.g.loads(p,z,d['mass'][i])


def run(code,mode,n=32,nz=52,*,events=None,years=500):
    n,nz = int(n),int(nz)
    assert mode in ('add','exchange')
    key = f'{code}-{mode}-{n}-{nz}'
    g = Cells(n,nz)
    if events is None:
        assert code in CODES and years==500
        d = supply(code,500)
        d['area'] = areas(code,d)
    else:
        d = events
    e = Events(code,d)
    theta = 660.e3/np.tan(DIP)/R
    e.bins = g.bin(np.cos(theta)*d['pos']+np.sin(theta)*d['direction'])
    ex = Exchange(g) if mode=='exchange' else None
    rock,cold,hot = np.zeros((3,*g.shape))
    incoming = lost = supplied = exported = displaced = 0.
    max_c = np.max(d['mass']/(d['area']*THICK))
    log,series = [],[]
    start = time.monotonic()
    x = np.zeros((len(g.g.r),len(D)),complex)
    for t in range(years-1,-1,-1):
        vol,m = injection(g,e,t,1.)
        faces = g.flow(x)
        incoming += vol.sum()
        supplied += m.sum()
        if ex and vol.any():
            extra = ex.flux(vol)
            displaced -= extra[0][0].sum()
            np.testing.assert_allclose(displaced,incoming,rtol=1.e-10)
            for f,v in zip(faces,extra):
                f += v
        rate,defect = check(faces,g.volume,g.layer,vol if ex else None)
        assert defect<1.e-10
        sub = max(1,int(np.ceil(rate/.45)))
        dt = 1./sub
        for _ in range(sub):
            lost += transport(rock,g.volume,faces,dt)[0]
            exported += transport(cold,g.volume,faces,dt)[0]-transport(hot,g.volume,faces,dt)[0]
            rock[g.layer] += vol*dt/g.volume[g.layer]
            cold[g.layer] += m*dt/g.volume[g.layer]
        absorbed,emitted,wall = g.conduct(cold,hot)
        assert min(rock.min(),cold.min(),hot.min())>=0.
        if ex:
            assert rock.max()<=1.+1.e-10 and cold.max()<=max_c*(1.+1.e-10)
        parent = (rock*g.volume).sum()
        thermal = ((cold-hot)*g.volume).sum()
        error = max(abs(parent+lost-incoming)/max(1.,incoming),
                    abs(thermal+exported+15*(years-t)*UNIT-supplied)/max(UNIT,supplied))
        assert error<1.e-10
        x = g.loads(cold-hot)+upper(g,e,t)
        if t%5==0:
            series.append(x)
        log.append(dict(ma=t,supplied=supplied,thermal=thermal,export=exported,vol=incoming,
                        displaced=displaced,retained=parent,lost=lost,peak=rock.max(),cold=cold.max(),
                        hot=hot.max(),base=rock[-1].max(),absorbed=absorbed/UNIT,emitted=emitted/UNIT,
                        wall=wall,defect=defect,error=error,steps=sub))
        if t%50==0:
            print(key,t,round(rock.max(),3),sub,round(time.monotonic()-start,1),flush=True)
    arrived = e.enter>=0
    np.testing.assert_allclose(incoming,d['area'][arrived].sum()*THICK,rtol=1.e-10)
    np.testing.assert_allclose(supplied,d['mass'][arrived].sum(),rtol=1.e-10)
    if events is not None:
        assert np.isfinite(x).all() and np.abs(x).max()>0 and incoming>0
        return log
    save(OUT/(key+'.csv'),log)
    np.savez(OUT/(key+'.npz'),x=np.stack(series[::-1]),rock=rock,cold=cold,hot=hot,faces=g.faces)


if __name__=='__main__':
    if len(sys.argv)>1:
        run(*sys.argv[1:])
    else:
        for size in [(32,52),(48,52),(32,104)]:
            verify(*size)
