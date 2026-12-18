"""Signed depth budget with the exact radial donors used by the full coupled flux."""
import sys
import numpy as np
from numba import njit
from run251 import run, Path, transport, save, mf
from flow245 import limited
from run249 import sheet

LABELS = ('older_farallon','older_other','recent','fixed')


@njit(cache=True)
def accumulate(c,a,q,dt,weight):
    # Internal face k connects shallower k-1 to deeper k. Split the signed
    # flux after choosing the donor and slope from the actual full field.
    nz,ny,nx = c.shape
    for k in range(1,nz):
        for i in range(ny):
            for j in range(nx):
                if q[k,i,j]==0.:
                    continue
                down = q[k,i,j]>0.
                u = k-1 if down else k
                b = c[u,i,j]
                if b<=0. or a[u,i,j]==0.:
                    continue
                h = limited(c[u-1,i,j],b,c[u+1,i,j])/b if 0<u<nz-1 else 0.
                weight[k,i,j] += dt*a[u,i,j]*(1.+h if down else 1.-h)


class Budget:
    def __init__(self,g,e,tag,z,supply):
        self.g,self.e,self.z,self.supply = g,e,z,supply
        self.weight = np.zeros((len(z)+1,*g.shape[1:]))
        self.tags = np.zeros((3,*g.shape))
        self.masks = [tag==i for i in (0,1,3)]
        self.groups = [Path(e.mode,e.mode,{k:v[m] for k,v in e.d.items()},np.zeros(m.sum(),bool))
                       for m in self.masks]
        self.paid = np.zeros(3)
        self.lost = np.zeros(3)
        self.rows = []
        self.net = self.diff = 0.
        self.unit = np.r_[0.,np.diff(z),0.][:,None,None]/supply

    def start(self,t,x,q,take):
        g,e = self.g,self.e
        self.weight.fill(0.)
        self.src = np.zeros((3,*g.shape[1:]))
        ij = tuple(v[take] for v in e.bins)
        for v,j in zip(self.src,self.masks):
            np.add.at(v,ij,e.d['mass'][take]*j[take])
        self.paid += self.src.sum((1,2))
        if t<100:
            groups = [g.thermal(v,g.limit)+g.incoming(a,t+1,g.limit) for v,a in zip(self.tags,self.groups)]
            groups.insert(2,x-sum(groups))
            self.fields = {}
            zero = np.zeros_like(x)
            for label,b in zip(LABELS,groups):
                self.fields[label+'_direct'] = g.flux(b,zero[0])[0]
                self.fields[label+'_stress'] = g.flux(zero,sheet(g,b,'partial',g.limit))[0]
            total = sum(self.fields.values())
            self.fields['return_flow'] = q[0]-total
            self.down = q[0]
            degree = mf.alm_l(g.limit)
            self.bands = {}
            for lo,hi in [(1,2),(3,4),(5,8),(9,12)]:
                if lo<=g.limit:
                    b = x*((degree>=lo)&(degree<=hi))
                    self.bands[f'degree{lo}_{hi}'] = g.flow(b)[0]
            assert np.max(abs(total-sum(self.bands.values())))<1.e-10*max(1.,abs(total).max())

    def step(self,c,a,q,dt):
        if hasattr(self,'fields'):
            accumulate(c,a,q[0],dt,self.weight)
        for i,b in enumerate(self.tags):
            if self.paid[i]>0:
                self.lost[i] += sum(transport(b,self.g.volume,q,dt,carrier=c))
                b[self.g.layer] += self.src[i]*dt/self.g.volume[self.g.layer]

    def finish(self,t,c,a,steps):
        g = self.g
        for i,b in enumerate(self.tags):
            if self.paid[i]>0:
                g.conduct(b,1.)
                assert abs((b*g.volume).sum()+self.lost[i]-self.paid[i])<1.e-10*self.paid[i]
        assert self.tags.min()>=0 and (self.tags.sum(0)-c).max()<1.e-10
        if not steps:
            return
        obs = steps[-1]
        scale = self.weight*self.unit
        components = {k:np.vdot(scale,v).real for k,v in self.fields.items()}
        degrees = {k:np.vdot(scale,v).real for k,v in self.bands.items()}
        adv = np.vdot(scale,self.down).real
        assert abs(adv-sum(components.values()))<1.e-7
        self.net += adv
        self.diff += obs['diffusion']
        # A departing tracer exits at the top cell's centre. All arrivals
        # begin at the injection cell's centre.
        exit_term = obs['lost']*(self.z[g.layer]-self.z[0])/self.supply
        delta = obs['kg']*(obs['depth']-self.z[g.layer])/self.supply
        error = delta-self.net-self.diff-exit_term
        assert abs(error)<.001, (t,error)
        self.rows.append(dict(t=t,adv=adv,diff=obs['diffusion'],exit_term=exit_term,delta=delta,
                              error=error,**components,**degrees))

    def save(self,dest):
        save(dest/'vertical.csv',self.rows)


if __name__=='__main__':
    case = sys.argv[1]
    degree = int(sys.argv[2]) if len(sys.argv)>2 else 8
    if case.endswith('earlier'):
        from coverage251 import run_case
        run_case(case[0],'earlier',degree,account=Budget)
    else:
        run(case,'both',degree,account=Budget)
