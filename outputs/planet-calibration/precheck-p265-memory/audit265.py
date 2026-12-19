"""Signed budgets on the common radial operator. Positive flow is equatorward."""
from history265 import OUT,CODES,STARTS,supply,file,read,save,np,sys
from pulse264 import mf,Compare,J,FACTOR,YEAR,W,prod,rms
from reset265 import ARMS,store
from audit259 import DATA
from common263 import MODELS,native
from score264 import NORM,GROUPS
from budget232 import geoids,metrics

EDGES = np.r_[np.arange(300,2800,50),np.linspace(2800,2891,10)]
# Match the model's shell-centre partition, including 650-700 in the lower mantle.
BANDS = dict(upper=(300,650),middle=(650,1700),deep=(1700,2500),base=(2500,2891))


def seismic(name):
    z,edge,y = native(name)
    share = np.maximum(0,np.minimum(EDGES[1:,None],edge[1:])-np.maximum(EDGES[:-1,None],edge[:-1]))
    x = (share/np.diff(edge))@y
    np.testing.assert_allclose(x.sum(0),y.sum(0),atol=.0001)
    return x


class Audit:
    def __init__(self):
        c = Compare()
        self.g = c.g
        self.flow = FACTOR*YEAR*c.op.response[2,c.at,1,c.j]
        self.obs = {name:seismic(name) for name in MODELS}
        self.tables = {k:[] for k in ('scores','layers','cohorts','dated','paths','plates')}
        self.refs = dict(geoids())
        with np.load(DATA/'historical_geoid/geoid.npz') as f:
            self.mf0 = {int(t):rms(a,2,2) for t,a in zip(f['age_ma'],f['geoid'])}

    def score(self,x):
        g = self.g
        n = g.k.geoid(x)
        a = metrics(n,g.k.surface(x)[0]/3300.)
        return dict(chambat=a['chambat_VR'],nakiboglu=a['nakiboglu_VR'],long=a['long_m'],whole=a['rms'],
                    zonal=n[J].real/NORM,flow=self.flow@x[:,J].real)

    def measure(self,x,meta,parts):
        g = self.g
        v = g.op.coefficients(x)[:,0]
        n = g.k.geoid(x)
        grad = {key:(2*ref-n)/prod(ref,ref) for key,ref in self.refs.items()}

        def budget(a):
            work = -mf.G*(g.r**2@((a*v.conj()).real@W))/YEAR/1.e12
            b = g.k.geoid(a)
            return dict(flow=self.flow@a[:,J].real,zonal=b[J].real/NORM,work=work,
                        **{key:prod(b,y) for key,y in grad.items()})

        target = budget(x)
        assert target['work']>0
        for key in self.refs:
            np.testing.assert_allclose(target[key],self.score(x)[key],atol=1.e-8)
        for kind,sub in [('layers',{'total':x}),*parts.items()]:
            np.testing.assert_allclose(sum(sub.values()),x,atol=.001,rtol=1.e-7)
            rows = []
            for band,(lo,hi) in BANDS.items():
                take = (g.z>=1000*lo)&(g.z<1000*hi)
                for label,y in sub.items():
                    a = take[:,None]*y
                    col = a.sum(0)/(1000*(hi-lo))
                    values = dict(density=rms(col),signed=col[J].real/NORM)
                    if kind=='layers':
                        for key,ref in self.obs.items():
                            b = ref[take].sum(0)/(1000*(hi-lo))
                            values[key] = prod(col,b)/rms(col)/rms(b)
                            values[key+'_error'] = rms(col-b)
                    rows.append(dict(**meta,band=band,group=label,**budget(a),**values))
            for k,val in target.items():
                np.testing.assert_allclose(sum(r[k] for r in rows),val,atol=1.e-6,rtol=0.)
            self.tables[kind].extend(rows)
        return target['work']

    def history(self,code,start,seed=262,arm='control'):
        g = self.g
        name = file(code,start,seed) if arm=='control' else store(code,arm)
        d = supply(code,start)
        meta = dict(code=code,start=start,seed=seed,arm=arm)
        log = read(name.with_suffix('.csv'))
        assert len(log)==start and max(float(r['error']) for r in log)<1.e-10
        np.testing.assert_allclose([float(r['tw']) for r in log],15.,rtol=1.e-10)
        with np.load(name) as f:
            series = f['x']
            p,z,ids,live,peak,hp,hz,hm = [f[k] for k in ('pos','z','ids','live','maximum','hp','hz','hm')]
        assert len(series)==start//5 and max(z.max(),hz.max())<=2891.e3
        m = d['mass'][ids]*live
        age = d['burial'][ids]
        np.testing.assert_allclose(m.sum()-hm.sum(),float(log[-1]['thermal']),rtol=1.e-10)
        old = age>=250
        base = z>=2500.e3
        if arm!='control':
            # Only post-reset sampled maxima are meaningful for these cases.
            peak = np.load(name.parent/(code+'-peak5.npy'))[ids]
        back = (peak>=2500.e3)&~base
        pair = 100000*d['donor'][ids].astype(int)+d['host'][ids].astype(int)
        hot = g.loads(hp,hz,-hm)

        def split(groups):
            assert (sum(groups.values(),np.zeros(len(ids),int))==1).all()
            return dict(heat=hot,**{k:g.loads(p[t],z[t],m[t]) for k,t in groups.items()})

        groups = {k:pair==v for k,v in GROUPS.items()}
        groups.update(old=old,other=~old&~np.isin(pair,list(GROUPS.values())))
        paths = {label+'_'+key:use&mask for label,use in [('older',old),('recent',~old)]
                 for key,mask in [('back',back),('base',base),('other',~base&~back)]}
        parts = dict(cohorts=split({str(a):(age>=a)&(age<a+50) for a in range(0,start,50)}),
                     paths=split(paths),plates=split(groups))
        work = self.measure(series[0],meta,parts)
        self.tables['scores'].append(dict(**meta,**self.score(series[0]),work=work,
             base=m[base].sum()/1.e21,oldbase=m[base&old].sum()/1.e21,warmbase=hm[hz>=2500.e3].sum()/1.e21,
             cold=m.sum()/1.e21,old=m[old].sum()/1.e21,returned=m[old&back].sum()/1.e21,
             heat=hm.sum()/1.e21,error=max(float(r['error']) for r in log)))
        for i,x in enumerate(series):
            n = g.k.geoid(x)
            self.tables['dated'].append(dict(**meta,age=i*5,flow=self.flow@x[:,J].real,
                                              zonal=n[J].real/NORM,degree2=rms(n,2,2),mf0=self.mf0.get(i*5,'')))
        print(code,start,seed,round(self.tables['scores'][-1]['flow'],3),flush=True)

    def main(self,controls=False):
        for code,x in self.obs.items():
            meta = dict(code=code,start=0,seed=0,arm='seismic')
            self.measure(x,meta,{})
        for code in CODES:
            if controls:
                for arm in ARMS:
                    self.history(code,500,arm=arm)
                continue
            for start in STARTS:
                self.history(code,start)
            self.history(code,500,265)
        for k,v in self.tables.items():
            save(OUT/(('reset-' if controls else '')+k+'.csv'),v)


if __name__=='__main__':
    Audit().main(sys.argv[1:]==['reset'])
