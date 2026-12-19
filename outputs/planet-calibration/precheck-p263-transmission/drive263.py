"""Trace the change in today's zonal coefficient along the actual paths."""
from paths263 import OUT,PRIOR,run,R,np,mf,sys,inputs
from common263 import D,grid,read
from project263 import adjoint


class Drive:
    def __init__(self,code):
        self.code = code
        self.path = PRIOR/f'{code}-limited-262-9-1-2048-open.npz'
        d = inputs(code)
        with np.load(self.path) as f:
            keep = (f['maximum']>0)&(f['live']>0)
            ids,z,live = [f[k][keep] for k in ('ids','z','live')]
        g = grid(9,'open')
        j = g.index(z)
        w = d['mass'][ids]*live*g.factor[j]/g.r[j]**2*np.minimum(1.,(2891.e3-z)/(.5*g.width))
        self.weight = np.zeros(len(d['mass']))
        self.weight[ids] = w*g.k.geoid_kernels()[0][2,j]*3*np.sqrt(5)/(8*np.pi)
        self.g,self.z,self.j = g,g.z,np.arange(len(g.z))
        self.bands = np.searchsorted([660.e3,1700.e3,2500.e3],g.z,side='right')
        self.rows = []

    def track(self,g,x,r,ids,live,hp,hz,hm,take,step,end,age):
        w = self.weight[ids[take]]
        self.keep = w!=0.
        self.w = w = w[self.keep]
        if not len(w):
            return
        k = take[self.keep]
        p,z = r.pos[k],r.z[k]
        q = end[self.keep]
        self.q = q[:,2].copy()
        cosine = (q*p).sum(1)
        angle = np.arccos(cosine.clip(-1,1))
        # Project the exact difference of squares onto the z component
        # of the great-circle update, keeping the cosine term separate.
        a = w*(q[:,2]+p[:,2])
        dz = a*(q[:,2]-p[:,2])
        geom = a*(cosine-1.)*p[:,2]
        v = np.zeros_like(p)
        v[:,2] = a*step[self.keep]*1.e6/(R-z)*np.sinc(angle/np.pi)
        b = adjoint(self,p,z,v)
        parts = np.zeros((4,4,6))
        groups = np.where(D==1,0,np.where(D==2,1+mf.alm_m(31),np.where(D<=8,4,5)))
        for source in range(4):
            c = g.op.coefficients(x*(self.bands==source)[:,None])
            contribution = (b.conj()*c[:,1]).real
            for level in range(4):
                block = contribution[self.bands==level].sum(0)
                parts[source,level] = [block[groups==i].sum() for i in range(6)]
        np.testing.assert_allclose(parts.sum()+geom.sum(),dz.sum(),atol=1.e-7)
        self.rows.append([age,parts,geom.sum(),0.])

    def diffusion(self,p):
        if len(self.w):
            self.rows[-1][-1] = self.w@(p[self.keep,2]**2-self.q**2)

    def finish(self,ids,p,z,live,x):
        with np.load(self.path) as f:
            for k,v in dict(ids=ids,pos=p,z=z,live=live,x=x).items():
                np.testing.assert_array_equal(f[k],v)
        age,parts,geom,thermal = map(np.asarray,zip(*self.rows))
        ref, = [float(r['change']) for r in read(OUT/'zonal.csv')
                if (r['code'],r['lo'],r['group'],r['n'])==(self.code,'-1','all','9')]
        np.testing.assert_allclose(parts.sum()+geom.sum()+thermal.sum(),ref,atol=1.e-6)
        np.savez(OUT/(self.code+'-drive.npz'),age=age,parts=parts,geom=geom,thermal=thermal)
        print(self.code,'source x level',parts.sum((0,3)),'degree',parts.sum((0,1,2)),
              'geometry',geom.sum(),'diffusion',thermal.sum())


if __name__=='__main__':
    code = sys.argv[1]
    run(code,'limited',trace=Drive(code))
