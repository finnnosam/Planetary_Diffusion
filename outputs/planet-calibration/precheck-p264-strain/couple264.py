"""Couple low-mode lateral viscosity and the radial complement to the heat-marker replay."""
from strain264 import Grid,Solver,mf,np,ducc0,D
from pulse264 import sys,OUT,save,FACTOR,J,run,events


class Coupled:
    def __init__(self,g,mode='full',limit=8,n=16,refine=2,contrast=100,scale=1.):
        self.radial = g.op
        self.g = g
        self.mode,self.contrast,self.scale = mode,contrast,scale
        self.s = Solver(g,limit,n,refine,mode!='poloidal')
        self.log = []

    def evaluate(self,x):
        s = self.s
        delta,t = s.viscosity(x,self.contrast,self.mode,self.scale)
        q = s.solve(x,delta)
        a = self.radial.coefficients(x)
        v = np.concatenate([a,np.zeros_like(a[:,:1])],axis=1)
        v[:,:,s.low] = q['velocity']
        stats = {k:q[k] for k in ('error','iterations','defect','toroid')}
        stats.update(maximum=t.max(),contrast=1.+delta.max(),saturated=(t>=1300.).mean(),
                     flow=FACTOR*v[47:49,1,J].real.mean())
        return v,q,stats

    def coefficients(self,x):
        v,q,stats = self.evaluate(x)
        self.log.append(stats)
        return v

    def velocity(self,coeff,pos,depth,cut):
        layer = np.minimum(((depth-cut)//mf.LAYER_M).astype(int),len(coeff)-1)
        radial = np.empty(len(pos))
        tangent = np.empty_like(pos)
        loc = mf.fields.node_loc(pos)
        for j in np.unique(layer):
            take = np.flatnonzero(layer==j)
            points = loc[take]
            radial[take] = mf._synthesis(coeff[j,0],31,points,1)
            e = coeff[j,1:]*np.sqrt(D*(D+1))
            gt,gp = ducc0.sht.experimental.synthesis_general(alm=e,spin=1,lmax=31,loc=points,
                                                            epsilon=1e-10,nthreads=1)
            et,ep = mf._tangent_basis(points)
            tangent[take] = gt[:,None]*et+gp[:,None]*ep
        return radial,tangent


CASES = dict(full={},mean=dict(mode='mean'),poloidal=dict(mode='poloidal'),
             normalized=dict(mode='normalized'),balanced=dict(mode='normalized',older=True),
             mild=dict(contrast=10),fine=dict(limit=12,n=24),sharp=dict(scale=.75),
             inherited=dict(older=True),uniform=dict(contrast=1),short=dict(sub=2))


def coupled(case):
    options = CASES[case].copy()
    old = options.pop('older',False)
    sub = options.pop('sub',1)
    g = Grid()
    g.op = Coupled(g,**options)
    return g,old,sub


def simulate(code,case):
    g,old,sub = coupled(case)
    dest = OUT/case
    dest.mkdir(exist_ok=True)
    def snap(g,age,x,*args):
        elapsed = len(g.op.log)
        if age%50==0:
            print(case,age,elapsed,g.op.log[-1]['iterations'],flush=True)
    run(code,'limited',sub=str(sub),solver=g,events=events(code,old),start_age=500 if old else 250,
        folder=dest,snapshot=snap)
    save(dest/(code+'-steps.csv'),g.op.log)


if __name__=='__main__':
    simulate(*sys.argv[1:])
