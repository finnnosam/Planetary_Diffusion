"""Present geographic comparisons on the same operator as the seismic loads."""
from history268 import OUT,CASES,CODES,sys,file,read,save,np,supply,Smooth,Study,R,J,DEGREES,rms
from influence268 import parcels,inner
from identity268 import identity
from audit265 import BANDS,prod
from common263 import Compare,YEAR
from stream267 import L,D
from area267 import W
from wall262 import UNIT


def select(g,band):
    lo,hi = BANDS.get(band,(300,2891))
    return ((g.z>=lo*1.e3)&(g.z<hi*1.e3))[:,None]


class Present:
    def __init__(self):
        self.a = Study()
        self.g = Smooth()
        c = Compare()
        np.testing.assert_array_equal(self.g.r,self.a.g.r)
        self.h = c.op.response[:,c.at,1][:,c.j]*YEAR*1.e3
        j, = np.flatnonzero(c.z==2200)
        self.v = c.op.response[:,j,0][:,c.j]*YEAR*1.e3
        self.r = R-2700.e3
        self.tables = {k:[] for k in ('scores','regions','currents','pairs','burial','changes','time')}
        self.ref = {}
        for label,y in self.a.obs.items():
            self.compare('seismic',label,y)

    def compare(self,case,code,x):
        g = self.g
        values = []
        for band in (*BANDS,'total'):
            y = x*select(g,band)
            h = np.einsum('kj,jk->k',self.h[D],y)*DEGREES
            v = np.einsum('kj,jk->k',self.v[D],y)*DEGREES
            # Angular divergence is -l(l+1) times the velocity potential / radius.
            converge = L*h*(1.e3/self.r)
            zonal = self.a.flow@y[:,J].real
            np.testing.assert_allclose(zonal,-1.5*np.sqrt(5/(4*np.pi))*h[J].real,atol=1.e-9)
            values.append([h,v])
            lo,hi = BANDS.get(band,(300,2891))
            rho = y.sum(0)*DEGREES/((hi-lo)*1000.)
            meta = dict(case=case,code=code,band=band)
            stats = dict(**meta,flow=zonal,speed=rms(np.sqrt(L)*h),vertical=rms(v),density=rms(rho))
            if case=='seismic':
                self.ref[code,band] = h,v,rho
            else:
                for label in self.a.obs:
                    rh,rv,b = self.ref[label,band]
                    stats[label+'_motion'] = rms(np.sqrt(L)*(h-rh))
                    stats[label+'_parallel'] = prod(L*h,rh)/prod(L*rh,rh)
                    stats[label+'_cos'] = prod(L*h,rh)/(rms(np.sqrt(L)*rh)*stats['speed'])
                    stats[label+'_error'] = rms(rho-b)
                    stats[label+'_density'] = prod(rho,b)/(rms(b)*rms(rho))
            self.tables['currents'].append(stats)
            for key,mask in self.a.project.items():
                def mean(a):
                    return (mask*a).real.sum()
                self.tables['regions'].append(dict(**meta,region=key,density=mean(rho),
                                                   convergence=mean(converge),rise=mean(v)))
        np.testing.assert_allclose(np.sum(values[:-1],axis=0),values[-1],atol=1.e-9)

    def partition(self,case,code,d,f,x,hot):
        g = self.g
        ids = f['ids']
        p,z,m = f['pos'],f['z'],d['mass'][ids]*f['live']
        age = d['burial'][ids]
        donor,host = d['labels']
        np.testing.assert_allclose(g.loads(p,z,m)+hot,x,atol=.001,rtol=1.e-7)
        flow = np.zeros_like(x)
        flow[:,J] = self.a.flow
        asia = self.a.project['asia'].conj()*DEGREES/W
        kernels = dict(flow=flow,midflow=flow*select(g,'middle'),
                       midAsia=asia*select(g,'middle')/1050.e3,
                       deepAsia=asia*select(g,'deep')/800.e3)
        values = {}
        def record(which,table,**kw):
            self.tables[table].append(dict(case=case,code=code,**kw,
                 **{k:float(v[which].sum()) for k,v in values.items()}))
        for label,a in kernels.items():
            cold = parcels(g,a,p,z,m)
            np.testing.assert_allclose(cold.sum(),inner(a,x-hot),atol=1.e-6)
            values[label] = np.r_[cold,inner(a,hot)]
        for t in range(0,500,50):
            record(np.r_[(age>=t)&(age<t+50),False],'burial',age=t)
        record(-1,'burial',age='warm')
        group,inv = np.unique(np.column_stack([donor[ids],host[ids],(age//50).astype(int)]),
                              axis=0,return_inverse=True)
        columns = {k:np.bincount(inv,v[:-1]) for k,v in values.items()}
        for j,(a,b,t) in enumerate(group):
            self.tables['pairs'].append(dict(case=case,code=code,donor=a,host=b,age=t*50,
                                             **{k:v[j] for k,v in columns.items()}))
        record(-1,'pairs',donor='warm',host='',age='')
        for label,a in kernels.items():
            np.testing.assert_allclose(values[label].sum(),inner(a,x),atol=1.e-6)

    def history(self,case,code,d,baseline):
        path = file(code,case)
        rows = read(path.with_suffix('.csv'))
        sub = 2 if case=='half' else 1
        np.testing.assert_array_equal([float(r['age']) for r in rows],np.arange(500*sub-1,-1,-1)/sub)
        np.testing.assert_allclose([float(r['tw']) for r in rows],15.,atol=1.e-8)
        err = max(float(r['error']) for r in rows)
        assert err<1.e-10 and min(float(r['gap']) for r in rows)>=0.
        end = rows[-1]
        with np.load(path) as f:
            series = f['x']
            assert len(series)==100
            np.testing.assert_array_equal(f['radii'],self.g.r)
            x = series[0]
            self.compare(case,code,x)
            hot = self.g.loads(f['hp'],f['hz'],-f['hm'])
            self.partition(case,code,d,f,x,hot)
            ids = f['ids']
            assert len(np.unique(ids))==len(ids)
            rock = d['mass'][ids]
            live = f['live']
            assert (live>=0).all() and (live<=1).all() and (f['hm']>=0).all()
            np.testing.assert_allclose(rock.sum()+float(end['rock_exit']),d['mass'].sum(),rtol=1.e-10)
            np.testing.assert_allclose(rock@live-f['hm'].sum()+float(end['export'])+7500*UNIT,
                                       d['mass'].sum(),rtol=1.e-10)
            old = (d['burial'][ids]>=250)&(f['maximum']>=2500.e3)&(f['z']<2500.e3)
            returns = self.g.loads(f['pos'][old],f['z'][old],(rock*live)[old])
            meta = dict(code=code,case=case)
            self.tables['scores'].append(dict(**meta,**self.a.score(x),error=err,
                heat=f['hm'].sum()/UNIT,hotflow=self.a.flow@hot[:,J].real,
                oldflow=self.a.flow@returns[:,J].real,absorbed=float(end['cold_loss'])/UNIT/500.,
                exported=float(end['export'])/UNIT))
        for i,y in enumerate(series):
            t = 5*i
            n = self.g.k.geoid(y)
            self.tables['time'].append(dict(**meta,age=t,degree2=rms(n,2,2),mf0=self.a.mf0.get(t,''),
                    flow=self.a.flow@y[:,J].real,rms=rms(n),relief=rms(self.g.k.surface(y)[0]/3300,1,31)))
            if baseline is not None:
                for label,other in baseline.items():
                    delta = y-other[i]
                    self.tables['changes'].append(dict(**meta,age=t,base=label,
                        geoid=rms(self.g.k.geoid(delta)),relief=rms(self.g.k.surface(delta)[0]/3300,1,31),
                        flow=self.a.flow@delta[:,J].real))
        return series

    def save(self):
        for key,rows in self.tables.items():
            if not rows:
                continue
            if key=='currents':
                for r in rows:
                    for k in rows[-1]:
                        r.setdefault(k,'')
            save(OUT/(key+'.csv'),rows)


def main(cases):
    a = Present()
    for code in CODES:
        d = supply(code,500)
        d['labels'] = identity(d)
        previous = {}
        for case in cases:
            y = a.history(case,code,d,previous)
            print(code,case,a.tables['scores'][-1]['chambat'],flush=True)
            previous[case] = y
    for case in cases:
        with np.load(file('local',case)) as l,np.load(file('earth',case)) as e:
            np.testing.assert_array_equal(l['x'][50:],e['x'][50:])
    a.save()


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
