"""Fixed time-dependent forcing. Inject identical free thermal sources on one clock."""
from base271 import OUT, file, np, save, sys, supply, R, UNIT
from volume270 import Cells, Events, upper, check, transport, DIP
from wall262 import CUT, inject, diffuse
from base269 import Smooth
from time import monotonic


class Markers:
    def __init__(self,seed):
        self.g = Smooth()
        self.p = np.empty((0,3))
        self.z = np.empty(0)
        self.m = np.empty(0)
        self.tag = np.empty(0,bool)
        self.rng = np.random.default_rng(seed)

    def step(self,x,p,m,iz):
        dt = np.ones(len(self.m))
        if len(dt):
            self.p,self.z = self.g.advect(x,self.p,self.z,dt)
        q,z,hit = diffuse(self.rng,self.p,self.z,dt)
        out = z<CUT
        assert not (out&hit).any()
        warm = self.m<0
        reclaim = -self.m[warm&hit].sum()
        budget = 15*UNIT+reclaim
        demand = self.m[hit&~warm].sum()
        absorbed = min(budget,demand)
        if demand:
            self.m[hit&~warm] *= 1-absorbed/demand
        emit = budget-absorbed
        keep = ~out&~(warm&hit)&(self.m!=0)
        count = 2048 if emit else 0
        hp,hz = inject(self.rng,count,1.) if count else (np.empty((0,3)),np.empty(0))
        exported = self.m[out].sum()
        hotout = -self.m[warm&out].sum()
        self.p = np.concatenate([q[keep],hp,p])
        self.z = np.r_[z[keep],hz,np.full(len(m),660.e3)]
        self.tag = np.r_[self.tag[keep],np.zeros(count,bool),iz]
        self.m = np.r_[self.m[keep],np.full(count,-emit/max(1,count)),m]
        hot = -self.m[self.m<0].sum()
        return self.m.sum(),hot,exported,hotout,absorbed,emit,reclaim

    def pulse(self):
        i = self.tag
        return self.p[i],self.z[i],self.m[i]

    def loads(self):
        return self.g.loads(self.p,self.z,self.m)


class Euler:
    def __init__(self,n,nz):
        self.g = Cells(n,nz)
        self.cold,self.hot,self.tag = np.zeros((3,*self.g.shape))

    def step(self,x,p,m,iz):
        from thermal247 import diffuse as conduct
        g = self.g
        q = g.flow(x)
        rate,err = check(q,g.volume)
        assert err<1.e-10
        steps = max(1,int(np.ceil(rate/.45)))
        coldout = hotout = 0.
        active = self.tag.any()
        for _ in range(steps):
            coldout += transport(self.cold,g.volume,q,1./steps)[0]
            hotout += transport(self.hot,g.volume,q,1./steps)[0]
            if active:
                transport(self.tag,g.volume,q,1./steps)
        absorbed = emit = reclaim = 0.
        dt = 1./g.steps
        for _ in range(g.steps):
            want = (self.cold[-1]*g.base).sum()
            back = (self.hot[-1]*g.base).sum()
            budget = 15*UNIT+back
            wall = max(budget-want,0.)/g.conductance
            k = g.radial.copy()
            if want>budget:
                k[-1] *= budget/want
            args = (g.volume,k,g.south,g.east,0.,dt)
            absorbed -= conduct(self.cold,*args)
            if active:
                conduct(self.tag,*args)
            net = conduct(self.hot,g.volume,g.radial,g.south,g.east,wall,dt)
            reclaim += dt*back
            emit += net+dt*back
        i,j = g.bin(p)
        src = m/g.volume[g.layer,i,0]
        np.add.at(self.cold[g.layer],(i,j),src)
        np.add.at(self.tag[g.layer],(i[iz],j[iz]),src[iz])
        hot = (self.hot*g.volume).sum()
        assert min(self.hot.min(),self.cold.min(),self.tag.min())>=0.
        return (self.cold*g.volume).sum()-hot,hot,coldout-hotout,hotout,absorbed,emit,reclaim

    def pulse(self):
        g = self.g
        k,i,j = np.nonzero(self.tag)
        th = (i+.5)*g.delta
        p = np.column_stack([np.sin(th)*np.cos(j*g.delta),np.sin(th)*np.sin(j*g.delta),np.cos(th)])
        z = R-.5*(g.faces[k]+g.faces[k+1])
        return p,z,self.tag[k,i,j]*g.volume[k,i,0]

    def loads(self):
        return self.g.loads(self.cold-self.hot)


def pulse_stats(s):
    p,z,m = s.pulse()
    if not len(m):
        return dict(pulse=0.,depth='',width='',spread='',deep='',base='')
    u = np.average(p,axis=0,weights=m)
    theta = np.arccos((p@(u/np.linalg.norm(u))).clip(-1.,1.))
    mean = np.average(z,weights=m)
    return dict(pulse=m.sum()/UNIT,depth=mean/1000,width=np.sqrt(np.average((z-mean)**2,weights=m))/1000,
                spread=np.sqrt(np.average(theta**2,weights=m))*180/np.pi,
                deep=m[(z>=1700.e3)&(z<2500.e3)].sum()/UNIT,base=m[z>=2500.e3].sum()/UNIT)


def run(code,n,nz):
    n,nz = int(n),int(nz)
    s = Markers(nz) if not n else Euler(n,nz)
    key = f'{code}-fixed-{n}-{nz}'
    d = supply(code,500)
    e = Events(code,d)
    with np.load(file(code,'coupled')) as f:
        series = f['x']
    theta = 660.e3/np.tan(DIP)/R
    pos = d['pos']*np.cos(theta)+d['direction']*np.sin(theta)
    # One burial year on the Asian segment of the Izanagi trench.
    lon = np.rad2deg(np.arctan2(d['pos'][:,1],d['pos'][:,0]))
    lat = np.rad2deg(np.arcsin(d['pos'][:,2]))
    pulse = (d['burial']==81)&(d['donor']==926)&(lon>=120)&(lon<140)&(lat>=35)&(lat<55)
    assert pulse.any()
    log = []
    total = lost = gross = returned = erased = hotloss = tagged = 0.
    zero = np.zeros_like(series[0])
    start = monotonic()
    for t in range(499,-1,-1):
        # Interpolate to the middle of the transport interval.
        j,a = divmod(t+.5,5.)
        j = int(j)
        x = (1.-a/5)*series[j]+(a/5)*(series[j+1] if j<99 else zero)
        i = (e.enter>=t)&(e.enter<t+1)
        m = d['mass'][i]
        thermal,hot,out,hotout,absorbed,emit,back = s.step(x,pos[i],m,pulse[i])
        lost += out
        hotloss += hotout
        total += m.sum()
        tagged += m[pulse[i]].sum()
        gross += emit
        returned += back
        erased += absorbed
        err = max(abs(thermal+lost+15*(500-t)*UNIT-total),abs(hot+hotloss+returned-gross),
                  abs(erased+gross-returned-15*(500-t)*UNIT))/max(total,UNIT)
        assert err<1.e-10
        if t%5==0:
            log.append(dict(ma=t,thermal=thermal/UNIT,warm=hot/UNIT,export=lost/UNIT,hotout=hotloss/UNIT,
                       injected=total/UNIT,tagged=tagged/UNIT,absorbed=erased/UNIT,gross=gross/UNIT,
                       returned=returned/UNIT,error=err,**pulse_stats(s)))
        if t%50==0:
            print(key,t,round(hot/UNIT),round(monotonic()-start,1),flush=True)
    np.testing.assert_allclose(tagged,d['mass'][pulse&(e.enter>=0)].sum())
    save(OUT/(key+'.csv'),log)
    np.save(OUT/(key+'.npy'),s.loads()+upper(s.g if n else s,e,0))


if __name__=='__main__':
    run(*sys.argv[1:])
