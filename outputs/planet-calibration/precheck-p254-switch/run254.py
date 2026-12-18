"""Branch the free thermal solver at common states, retaining all passive labels."""
import sys
from pathlib import Path as File
from copy import deepcopy
import numpy as np
sys.path.insert(0,str(File(__file__).resolve().parents[1]/'precheck-p253-pressure'))
from pressure253 import OUT as PRIOR, Interface, Thermal, save, read, R, mf
from motion253 import Motion
from track253 import basis, angles
from run252 import Path, history, load, geometry, Exchange, trace, transport, injection, check
from boundary252 import finish
from run249 import endpoint
from flow245 import adjoint

OUT = PRIOR.parent/'earth-switch-254'
OUT.mkdir(exist_ok=True)
LAW = dict(P='partial',T='pressure')


def dual(g,m):
    # Transpose the integrated flow onto its harmonic radial potential.
    # Both angular transforms use unweighted grid sums. Positive order
    # terms represent two conjugate coefficients of each real field.
    z,y = m.w
    d = g.faces_from_potential(z)[0]
    q = np.zeros_like(z)
    q[0] = z[0]*m.north[:,None]/m.z[0]
    n = g.faces_from_potential(q)[0]
    grad = np.zeros_like(z)
    grad[:-1] += y
    grad[1:] -= y
    edge = grad[:,:-1]*g.sin_edge
    n[:,:-1] -= edge
    n[:,1:] += edge
    w = np.where(mf.alm_m(g.limit)>0,2.,1.)
    return np.stack([[adjoint(row,g.limit)*w for row in a] for a in (d,n)])


def measure(g,m,spatial):
    mass = m.a*g.volume
    z = m.z
    deep = (z>=1700)&(z<2500)
    p = mass.sum((1,2))
    lon,lat = angles(mass.sum(0),spatial.xyz)
    sub = mass[deep].sum(0)
    dl,dt = angles(sub,spatial.xyz) if sub.sum() else (np.nan,np.nan)
    w = np.einsum('k,kij->ij',spatial.gain*deep,mass)
    a,b = np.einsum('lij,ij->l',spatial.basis,w)
    return dict(t=m.t,depth=p@z/p.sum(),lon=lon,lat=lat,dlon=dl,dlat=dt,
                deep=sub.sum()/m.total,base=p[z>=2500].sum()/m.total,smean2=a,s40rts=b,
                lost=m.lost/m.total,paid=m.paid/m.total)


class State:
    def __init__(self,g,e):
        self.c = np.zeros(g.shape)
        self.a = np.zeros(g.shape)
        self.motion = Motion(g,e)
        self.area = self.paid = self.export = self.lost = self.admitted = 0.
        self.log,self.iz,self.steps,self.dual,self.potential = [],[],[],[],[]


class Experiment:
    def __init__(self,code,degree):
        self.code = code
        g = self.g = Thermal(48,1,degree)
        self.ex = Exchange(g)
        if code=='local':
            d = load(code)
            target = geometry(d)[1]['Laramide']&(d['burial']>=75)
        else:
            d,_,target = history(code)
        self.d,self.target = d,target
        self.supply = d['mass'][target].sum()
        e = self.e = Path(code,'both',d,np.zeros_like(target))
        e.bins = g.bin(e.cross)
        assert not e.missing.any() and np.all(e.enter[target]>=0.)
        self.laws = {k:Interface(g,v) for k,v in LAW.items()}
        self.basis = basis(g)
        self.gain = g.p.geoid_kernels()[0][4,:-8]*g.factor[:-8]
        lon,theta = np.meshgrid(np.arange(g.n*2)*g.delta,(np.arange(g.n)+.5)*g.delta)
        self.xyz = np.stack([np.sin(theta)*np.cos(lon),np.sin(theta)*np.sin(lon),np.cos(theta)],axis=2)

    def step(self,s,t,law):
        g,e,d = self.g,self.e,self.d
        c,a,m = s.c,s.a,s.motion
        m.start(t,c,c[g.layer])
        m.pending = g.incoming(e,t+1,g.limit)
        m.x = g.thermal(c,g.limit)+m.pending
        m.sheet = law.evaluate(e,c,m.x,t+1,g.limit)
        vol,heat = injection(g,e,t,1.)
        extra = self.ex.flux(vol)
        q = g.flux(m.x,m.sheet)
        for v,w in zip(q,extra):
            v += w
        cfl,err = check(q,g.volume,g.layer,vol)
        err = max(err,abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum()))
        assert not q[0][-1].any()
        take = (e.enter>=t)&(e.enter<t+1)
        s.area += d['area'][take].sum()
        j = take&self.target
        src = np.zeros_like(heat)
        np.add.at(src,tuple(v[j] for v in e.bins),d['mass'][j])
        s.admitted += src.sum()
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        for _ in range(sub):
            m.step(c,q,extra,h,None)
            if s.admitted:
                s.lost += sum(transport(a,g.volume,q,h,carrier=c))
                a[g.layer] += src*h/g.volume[g.layer]
            s.export += sum(transport(c,g.volume,q,h))
            c[g.layer] += heat*h/g.volume[g.layer]
        m.diffuse(c,1.)
        m.finish(c)
        if m.paid:
            s.iz.append(measure(g,m,self))
        if t<75:
            u = dual(g,m)
            v = np.einsum('ijk,kj->ij',g.k[:,:,:len(g.r)],m.parts[2])
            np.testing.assert_allclose((u.conj()*v).real.sum((1,2)),[r['later'] for r in m.rows[-2:]],atol=1.e-8)
            s.dual.append(u)
            s.potential.append(v)
        if s.admitted:
            g.conduct(a,1.)
            s.steps.append(dict(t=t,**trace(g,a,m.z),admitted=s.admitted,lost=s.lost))
        s.paid += heat.sum()
        thermal = abs((c*g.volume).sum()+s.export-s.paid)/max(1.,s.paid)
        tracer = abs((a*g.volume).sum()+s.lost-s.admitted)/self.supply
        assert min(a.min(),c.min())>=0. and max((a-c).max(),(m.a-c).max())<1.e-10
        assert max(thermal,err,tracer)<1.e-10
        s.log.append(dict(t=t,volume=err,thermal=thermal,tracer=tracer,paid=s.paid,area=s.area))

    def finish(self,s,key):
        g,e,m = self.g,self.e,s.motion
        dest = OUT/f'{self.code}-{key}-{g.limit}-1'
        dest.mkdir(exist_ok=True)
        for k,v in [('mass',s.paid),('area',s.area)]:
            np.testing.assert_allclose(v,e.d[k][e.enter>=0].sum(),rtol=1.e-11)
        np.testing.assert_allclose([s.admitted,m.paid],[self.supply,m.total],rtol=1.e-12)
        x = g.thermal(s.c,31)+g.incoming(e,0,31)
        ys = {k:finish(g,x,law.evaluate(e,s.c,x,0,31)) for k,law in self.laws.items()}
        np.testing.assert_allclose(ys['P'],endpoint(g,x,'partial'),atol=1.e-8)
        ys['P'] = endpoint(g,x,'partial')
        y = ys[key[-1]]
        if len(set(key))==1:
            ref = PRIOR/f'{self.code}-{LAW[key[0]]}-{g.limit}-1'
            with np.load(ref/'final.npz') as f:
                for k,v in dict(x=x,y=y,a=s.a,r=g.r).items():
                    np.testing.assert_array_equal(v,f[k])
            with np.load(ref/'tags.npz') as f:
                np.testing.assert_array_equal(m.a,f['tags'][0])
            with np.load(ref/'grid.npz') as f:
                np.testing.assert_array_equal(s.c,f['c'])
        for name,rows in [('steps',s.steps),('checks',s.log),('track',s.iz),('motion',m.rows)]:
            save(dest/(name+'.csv'),rows)
        np.savez(dest/'weights.npz',u=s.dual,v=s.potential)
        np.savez(dest/'final.npz',x=x,y=y,a=s.a,r=g.r,**ys)
        print(dest.name,round(s.iz[-1]['depth']),round(s.iz[-1]['smean2'],4),flush=True)

    def branch(self,s,prefix):
        start,end = ((250,125),(125,75),(75,0))[len(prefix)]
        for k,law in self.laws.items():
            child = deepcopy(s,{id(self.g):self.g,id(self.e):self.e})
            for t in range(start-1,end-1,-1):
                self.step(child,t,law)
            if end:
                self.branch(child,prefix+k)
            else:
                self.finish(child,prefix+k)


if __name__=='__main__':
    exp = Experiment(sys.argv[1],int(sys.argv[2]))
    exp.branch(State(exp.g,exp.e),'')
