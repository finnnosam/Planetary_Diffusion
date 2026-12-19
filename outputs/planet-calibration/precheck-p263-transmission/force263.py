"""Transpose the flow solution at every step and recover the events doing the driving."""
from paths263 import Paths,sys,run,OUT,R,CUT,np,mf
from common263 import YEAR,D,W
from project263 import adjoint


class Forcing(Paths):
    def __init__(self,code):
        super().__init__(code)
        self.total = np.zeros((5,len(self.idx)))
        self.heat = np.zeros(5)
        self.expected = np.zeros(5)
        self.age_sum = np.zeros(len(self.idx))
        self.exposure = np.zeros((5,len(self.idx)))
        self.force_layer = np.zeros((5,2))
        self.grads = []
        self.epochs = []
        self.seen = set()

    def track(self,g,x,r,ids,live,hp,hz,hm,take,step,end,age):
        # Apply the velocity adjoint to exactly the realised chord directions.
        i = self.idx[ids[take]]
        k = np.flatnonzero((i>=0)&self.keep[i]&(r.z[take]>=2500.e3))
        if not len(k):
            return
        rows = i[k]
        ix = take[k]
        p,z = r.pos[ix],r.z[ix]
        bins = g.index(z)
        v = g.op.velocity(g.op.coefficients(x),p,CUT+(bins+.5)*mf.LAYER_M,CUT)[1]
        scale = step[k]*1.e6/(R-z)
        w = self.weight[rows]/self.weight[self.keep].sum()
        vec = self.direction[rows]*(w*scale*np.sinc(np.linalg.norm(v,axis=1)*scale/np.pi))[:,None]
        self.g,self.j,self.z = g,np.arange(len(g.z)),g.z
        a = adjoint(self,p,z,vec)
        b = np.zeros_like(a)
        for l in range(1,32):
            b[:,D==l] = YEAR*g.op.response[l,:,1].T@a[:,D==l]
        mid = (g.z>=660.e3)&(g.z<1700.e3)
        b[~mid] = 0.
        self.grads.append(b[mid])
        self.epochs.append(age)
        j = int(age)//50
        expected = np.vdot(b,x).real
        self.expected[j] += expected
        use = (r.z>=650.e3)&(r.z<1700.e3)
        source = ids[use]
        layer = g.index(r.z[use])
        q = r.mass[use]*live[use]*g.factor[layer]/g.r[layer]**2
        delta = np.zeros(len(q))
        positions = r.pos[use]
        for n in np.unique(layer):
            match = layer==n
            delta[match] = q[match]*mf.synthesis(b[n]/W,31,positions[match])
        self.total[j,source] += delta
        self.age_sum[source] += age*delta
        self.force_layer[j] += np.bincount((g.z[layer]>=1000.e3).astype(int),weights=delta,minlength=2)
        hot = np.vdot(b,g.loads(hp,hz,-hm)).real
        self.heat[j] += hot
        np.testing.assert_allclose(delta.sum()+hot,expected,atol=1.e-7)
        if age not in self.seen:
            self.exposure[j,source] += live[use]
            self.seen.add(age)

    def finish(self,ids,p,z,live,x):
        with np.load(self.path) as f:
            for k,v in dict(ids=ids,pos=p,z=z,live=live,x=x).items():
                np.testing.assert_array_equal(f[k],v)
        with np.load(OUT/(self.code+'.npz')) as f:
            np.testing.assert_allclose(self.expected,np.bincount(f['age'].astype(int)//50,
                weights=f['expected'],minlength=5),atol=1.e-6)
        np.savez(OUT/(self.code+'-force.npz'),total=self.total,heat=self.heat,age_sum=self.age_sum,
                 exposure=self.exposure,force_layer=self.force_layer,expected=self.expected,
                 epochs=self.epochs,grads=self.grads)
        print(self.code,self.expected,self.heat,self.force_layer)


if __name__=='__main__':
    code = sys.argv[1]
    run(code,'limited',trace=Forcing(code))
