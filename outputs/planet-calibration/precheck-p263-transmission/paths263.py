"""Keep the realised paths and timing separate from the present-day comparison."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p262-exchange'))
from trace262 import Trace,run,OUT as PRIOR,inputs,save,R,CUT,mf,np

OUT = PRIOR.parent/'earth-transmission-263'
OUT.mkdir(exist_ok=True)
CODES = ('local','earth')


class Paths(Trace):
    def __init__(self,code):
        super().__init__(code)
        self.parts = []
        self.res = np.zeros((len(self.idx),5))
        self.arrival = np.full(len(self.idx),np.nan)
        self.entered = np.zeros(len(self.idx),int)
        self.was = np.zeros(len(self.idx),bool)
        self.keep = self.back&self.pair&~self.start&(self.weight>0)

    def track(self,g,x,r,ids,live,hp,hz,hm,take,step,end,age):
        index = ids[take]
        depth = r.z[take]
        band = np.searchsorted([650.e3,1000.e3,1700.e3,2500.e3],depth,side='right')
        self.res[index,band] += step
        mid = (band==1)|(band==2)
        self.entered[index] += mid&~self.was[index]
        self.was[index] = mid
        new = index[np.isnan(self.arrival[index])]
        self.arrival[new] = age
        i = self.idx[index]
        k = np.flatnonzero((i>=0)&self.keep[i]&(band==4))
        if not len(k):
            return
        rows = i[k]
        ix = take[k]
        p,z = r.pos[ix],depth[k]
        bins = g.index(z)
        def vel(a):
            return g.op.velocity(g.op.coefficients(a),p,CUT+(bins+.5)*mf.LAYER_M,CUT)[1]
        v = vel(x)
        scale = step[k]*1.e6/(R-z)
        angle = np.linalg.norm(v,axis=1)*scale
        w = self.weight[rows]/self.weight[self.keep].sum()
        vec = self.direction[rows]*(w*scale*np.sinc(angle/np.pi))[:,None]
        m = vel(x*((g.z>=660.e3)&(g.z<1700.e3))[:,None])
        self.parts.append((p,z,vec,np.full(len(k),age),rows,(m*vec).sum(1),w*step[k]))

    def diffusion(self,p):
        pass

    def finish(self,ids,p,z,live,x):
        from score262 import read
        with np.load(self.path) as f:
            for k,v in dict(ids=ids,pos=p,z=z,live=live,x=x).items():
                np.testing.assert_array_equal(f[k],v)
        path,depth,vec,age,rows,expected,years = map(np.concatenate,zip(*self.parts))
        ref, = [float(a['middle']) for a in read(PRIOR/(self.code+'-trace.csv'))
                if (a['pair'],a['history'],a['lo'],a['depth'])==('entrant','return','-1','basal')]
        np.testing.assert_allclose(expected.sum(),ref,atol=1.e-6)
        np.savez(OUT/(self.code+'.npz'),p=path,z=depth,vec=vec,age=age,rows=rows,expected=expected,
                 years=years,res=self.res,arrival=self.arrival,entered=self.entered)
        print(self.code,len(rows),ref,years.sum())


if __name__=='__main__':
    code = sys.argv[1]
    run(code,'limited',trace=Paths(code))
