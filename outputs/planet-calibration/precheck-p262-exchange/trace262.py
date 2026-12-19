"""Allocate actual net horizontal travel, with no interventions in the solver."""
from run262 import run,sys,np,OUT,R,mf,save,CUT
from score262 import inputs,atl
from parcels244 import transport

NAMES = ('upper middle lower basal far other wall d1 d2_8 d9_31 '
         'recent intermediate old rest geometry diffusion').split()


class Trace:
    def __init__(self,code):
        self.code = code
        self.path = OUT/(code+'-limited-262-9-1-2048-open.npz')
        d = inputs(code)
        self.far = (d['donor']==902)&(d['host']==101)
        self.cohort = np.searchsorted([100.,150.],d['burial'],side='right')
        with np.load(self.path) as f:
            z = f['z']
            pos = f['pos']
            here = atl(pos)&(z>=1700.e3)&(z<2500.e3)
            ids = f['ids'][here]
            self.back = f['maximum'][here]>=2500.e3
            self.weight = d['mass'][ids]*f['live'][here]
        self.idx = np.full(len(self.far),-1)
        self.idx[ids] = np.arange(len(ids))
        entry,_ = transport({k:v[ids] for k,v in d.items()})
        a = pos[here]-entry
        self.distance = np.linalg.norm(a,axis=1)
        self.direction = a/self.distance[:,None]*(R-z[here])[:,None]/1000
        self.target = (self.direction*a).sum(1)
        self.pair = self.far[ids]
        self.birth = d['burial'][ids]
        self.tracks = np.zeros((len(ids),4,len(NAMES)))
        self.start = atl(entry)

    def track(self,g,x,r,ids,live,hp,hz,hm,take,step,end,age):
        ii = self.idx[ids[take]]
        self.use = select = np.flatnonzero(ii>=0)
        if not len(select):
            return
        self.rows = rows = ii[select]
        ix = take[select]
        p,z = r.pos[ix],r.z[ix]
        self.level = np.searchsorted([660.e3,1700.e3,2500.e3],z,side='right')
        self.end = end[select]
        bins = CUT+(g.index(z)+.5)*mf.LAYER_M
        def motion(c):
            _,v = g.op.velocity(c,p,bins,CUT)
            return v*(step[select]*1.e6/(R-z))[:,None]
        c = g.op.coefficients(x)
        arc = motion(c)
        angle = np.linalg.norm(arc,axis=1)
        unit = self.direction[rows]*np.sinc(angle/np.pi)[:,None]
        def part(d):
            return (motion(d)*unit).sum(1)
        adv = (arc*unit).sum(1)
        geom = (self.direction[rows]*(self.end-p)).sum(1)-adv
        band = np.searchsorted([660.e3,1700.e3,2500.e3],g.z,side='right')
        layers = [part(g.op.coefficients(x*(band==i)[:,None])) for i in range(4)]
        np.testing.assert_allclose(sum(layers),adv,atol=1.e-7)
        own = self.far[ids]
        far = part(g.op.coefficients(g.loads(r.pos[own],r.z[own],r.mass[own]*live[own])))
        hot = part(g.op.coefficients(g.loads(hp,hz,-hm)))
        one = part(c*(g.op.degree==1))
        mid = part(c*((g.op.degree>=2)&(g.op.degree<=8)))
        middle = own&(r.z>=650.e3)&(r.z<1700.e3)
        # The 650–700 km shell is centered at 675 km in this discrete model.
        group = self.cohort[ids]
        cohorts = []
        for j in range(3):
            take_j = middle&(group==j)
            q = g.loads(r.pos[take_j],r.z[take_j],r.mass[take_j]*live[take_j])
            cohorts.append(part(g.op.coefficients(q)))
        pieces = layers+[far,adv-hot-far,hot,one,mid,adv-one-mid]+cohorts+[layers[1]-sum(cohorts),geom]
        self.tracks[rows,self.level,:-1] += np.stack(pieces,axis=1)

    def diffusion(self,p):
        if len(self.use):
            delta = p[self.use]-self.end
            self.tracks[self.rows,self.level,-1] += (delta*self.direction[self.rows]).sum(1)

    def finish(self,ids,p,z,live,x):
        with np.load(self.path) as f:
            for k,v in dict(ids=ids,pos=p,z=z,live=live,x=x).items():
                np.testing.assert_array_equal(f[k],v)
        a = self.tracks.sum(axis=1)
        np.testing.assert_allclose(a[:,10:14].sum(1),a[:,1],atol=1.e-7)
        for use in [slice(0,4),slice(4,7),slice(7,10)]:
            np.testing.assert_allclose(a[:,use].sum(1)+a[:,-2:].sum(1),self.target,atol=1.e-6)
        rows = []
        for label,group in [('all',self.weight>0),('far',self.pair),('other',~self.pair),
                            ('entrant',self.pair&~self.start)]:
            for status,mask in [('all',self.weight>0),('return',self.back),('first',~self.back)]:
                for lo in (-1,50,100,150,200):
                    take = group&mask
                    if lo>=0:
                        take &= (self.birth>=lo)&(self.birth<lo+50)
                    w = self.weight[take]
                    if w.sum()==0:
                        continue
                    def mean(q):
                        return np.average(q[take],weights=w,axis=0)
                    for level,v in zip(['all',*NAMES[:4]],[a,*self.tracks.transpose(1,0,2)]):
                        rows.append(dict(pair=label,history=status,lo=lo,depth=level,kg=w.sum(),
                                         initial=mean(self.start),target=mean(self.target),**dict(zip(NAMES,mean(v)))))
        save(OUT/(self.code+'-trace.csv'),rows)
        print(rows[0])


if __name__=='__main__':
    code = sys.argv[1]
    run(code,'limited',trace=Trace(code))
