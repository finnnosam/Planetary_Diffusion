"""Matched depth and area averages, separated into the loads that drive the calculation."""
from functools import lru_cache
from heat266 import OUT,CASES,CODES,np,supply,UNIT,save,sys
from audit265 import Audit,read,J,prod,mf,BANDS,NORM,W
from pulse264 import D,rms
from regions265 import quadrature
from split264 import allocate

BOXES = dict(pacific=(-180,-30),africa=(0,-30),asia=(60,30))
DEPTHS = dict(middle=BANDS['middle'],deep=BANDS['deep'],base=BANDS['base'],lower=(1700,2891))
DEGREES = (D>=2)&(D<=8)


def regions():
    south,west,p,area = quadrature(24)
    result = {}
    for key,(x,y) in BOXES.items():
        idx, = np.flatnonzero((south==y)&(west==x))
        selected = p.reshape((len(south),-1,3))[idx]
        mask = mf.point_alm(selected,area[idx].ravel()/area[idx].sum(),31)
        result[key] = mask.conj()*W
    return result


@lru_cache(None)
def events(code):
    return supply(code,500)


def open_case(code,case):
    folder = OUT/case
    with np.load(folder/(code+'-sources.npz')) as f:
        path = folder/str(f['archive'])
        return path, f['split'], float(f['inherited'])


def endpoint(g,code,case):
    path,split,inherited = open_case(code,case)
    d = events(code)
    with np.load(path) as f:
        p,z,ids,live,peak,hp,hz,hm = [f[k] for k in ('pos','z','ids','live','maximum','hp','hz','hm')]
        series = f['x']
    log = read(path.with_suffix('.csv'))
    assert len(series)==100 and len(split)==20 and len(log)==500
    power = CASES[case].get('power',15.)
    np.testing.assert_allclose([float(r['tw']) for r in log],power,atol=1.e-8,rtol=0.)
    m = d['mass'][ids]*live
    before = d['burial'][ids]>=250
    back = (peak>=2500.e3)&(z<2500.e3)
    parts = dict(heat=g.loads(hp,hz,-hm))
    for key,use in [('old',before),('young',~before)]:
        for tag,mask in [('Back',back),('Other',~back)]:
            t = use&mask
            parts[key+tag] = g.loads(p[t],z[t],m[t])
    np.testing.assert_allclose(parts['heat'],split[0,0],atol=.001,rtol=1.e-7)
    np.testing.assert_allclose(parts['oldBack']+parts['oldOther'],split[0,1],atol=.001,rtol=1.e-7)
    np.testing.assert_allclose(sum(parts.values()),series[0],atol=.001,rtol=1.e-7)
    end = log[-1]
    np.testing.assert_allclose(d['mass'].sum(),d['mass'][ids].sum()+float(end['rock_exit']),rtol=1.e-10)
    np.testing.assert_allclose(m.sum()-hm.sum()+float(end['export'])+power*500*UNIT+inherited,
                               d['mass'].sum(),rtol=1.e-10)
    assert (m>=0).all() and (hm>=0).all() and min(float(r['gap']) for r in log)>=0
    error = max(float(r['error']) for r in log)
    assert error<1.e-10
    wall = np.array([float(r['wall_K']) for r in log])
    budget = dict(power=power,initial=inherited/UNIT,absorbed=float(end['cold_loss'])/UNIT/500,
                  emitted=float(end['net_hot'])/UNIT/500,remaining=hm.sum()/UNIT,
                  heatDeep=hm[(hz>=1700.e3)&(hz<2500.e3)].sum()/UNIT,
                  heatBase=hm[hz>=2500.e3].sum()/UNIT,cold=m.sum()/UNIT,
                  error=error,wall=wall[-20:].mean() if CASES[case].get('mode')!='uniform' else '')
    return series,split,parts,budget


class Study(Audit):
    def __init__(self):
        super().__init__()
        self.project = regions()
        self.rows = {k:[] for k in ('scores','regions','global','effects','dated','endpoint')}
        for code,x in self.obs.items():
            self.analyze(x,dict(code=code,case='seismic',age=0),{})

    def analyze(self,x,meta,pieces):
        g = self.g
        for band,(lo,hi) in DEPTHS.items():
            take = (g.z>=lo*1000)&(g.z<hi*1000)
            def column(v):
                return v[take].sum(0)/(1000*(hi-lo))
            col = column(x)
            if meta['age']==0:
                vals = dict(rms=rms(col),two=rms(col,2,2),higher=rms(col,3,8))
                for key,y in self.obs.items():
                    b = column(y)
                    vals[key] = prod(col,b)/rms(col)/rms(b)
                    vals[key+'_error'] = rms(col-b)
                self.rows['global'].append(dict(**meta,band=band,**vals))
            if band=='lower':
                continue
            for name,a in dict(total=x,**pieces).items():
                rho = column(a)
                row = dict(**meta,band=band,source=name)
                for label,mask in self.project.items():
                    y = (mask*rho).real
                    row[label] = y[DEGREES].sum()
                    row[label+'2'] = y[D==2].sum()
                    row[label+'38'] = y[(D>=3)&(D<=8)].sum()
                self.rows['regions'].append(row)

    def history(self,code,case,control):
        g = self.g
        meta = dict(code=code,case=case)
        series,split,parts,budget = endpoint(g,code,case)
        x = series[0]
        self.rows['scores'].append(dict(**meta,**self.score(x),**budget))
        for i,(hot,old) in enumerate(split):
            age = 25*i
            y = series[5*i]
            self.analyze(y,dict(**meta,age=age),dict(heat=hot,old=old,young=y-old-hot))
            v = g.k.geoid(y)
            self.rows['dated'].append(dict(**meta,age=age,flow=self.flow@y[:,J].real,
                                degree2=rms(v,2,2),higher=rms(v,3,8),mf0=self.mf0.get(age,'')))
        for name,y in dict(total=x,**parts).items():
            for band,(lo,hi) in BANDS.items():
                mask = (g.z>=lo*1000)&(g.z<hi*1000)
                b = y[mask].sum(0)/(1000*(hi-lo))
                self.rows['endpoint'].append(dict(**meta,source=name,band=band,
                    flow=self.flow[mask]@y[mask,J].real,zonal=g.k.geoid(y*mask[:,None])[J].real/NORM,
                    **{k:(w[DEGREES]@b[DEGREES]).real for k,w in self.project.items()}))
        if control is not None:
            changes = {k:g.k.geoid(v-control[k]) for k,v in parts.items()}
            allocate(g.k.geoid(sum(control.values())),g.k.geoid(x),changes,meta,self.rows['effects'])
        print(code,case,round(self.rows['scores'][-1]['chambat'],4),flush=True)
        return parts


def main(cases):
    s = Study()
    for code in CODES:
        control = s.history(code,'control',None)
        for case in cases:
            if case!='control':
                s.history(code,case,control)
    for k,rows in s.rows.items():
        if rows:
            save(OUT/(k+'.csv'),rows)


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
