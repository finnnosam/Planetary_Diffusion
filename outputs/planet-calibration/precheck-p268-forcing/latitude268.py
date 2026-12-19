"""Where and when the horizontal flow moves old cold weight in latitude."""
from history268 import OUT,CODES,sys,supply,np,file,save,R,J,Smooth,Study,DEGREES
from area267 import mf,D
from influence268 import parcels,functional,inner,direct
from modern268 import BANDS,select
from paths268 import source
from identity268 import identity


def route(a,g,code,case,rows,detail):
    d = supply(code,500)
    path = file(code,case)
    with np.load(path) as f:
        x = f['x'][::2]
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
    old = d['burial']>=250
    donor,host = identity(d)
    labels = np.column_stack([donor,host,(d['burial']//50).astype(int)])
    parts = []
    take = old[ids]&(peak>0)&(live>0)&(z>550.e3)&(z<1800.e3)
    ids,p,z,live,peak = [v[take] for v in (ids,p,z,live,peak)]
    f = np.zeros_like(x[0])
    f[:,J] = a.flow
    f *= select(g,'middle')
    polar = np.zeros_like(p)
    polar[:,2] = 1.
    value = parcels(g,f,polar,z,d['mass'][ids]*live)
    oldonly = case=='smooth'
    tr = np.load(path.parent/(code+('-traces.npy' if oldonly else '-all.npy')),mmap_mode='r')
    heat = np.load(path.parent/(code+'-heat.npy'),mmap_mode='r')
    r = mf.SlabRecord()
    delta = 660.e3*r.cd/(R*r.sd)
    entry = d['pos'][ids]*np.cos(delta)+d['direction'][ids]*np.sin(delta)
    index = (np.cumsum(old)-1)[ids] if oldonly else ids
    full = tr[:,index]
    clock = d['burial'][ids]-660.e3/(d['speed'][ids]*r.sd*1.e6)
    # Build the exact piecewise budget using the sampled positions. The first
    # short interval from the unsampled release to a snapshot stays in the residual.
    def point(i):
        if i>=len(full):
            return entry, np.full(len(ids),660.e3), np.zeros(len(ids),bool)
        valid = (clock>=10*i)&np.isfinite(full[i,:,3])
        xyz = np.where(valid[:,None],full[i,:,:3],entry)
        xyz /= np.linalg.norm(xyz,axis=1)[:,None]
        return xyz,np.where(valid,full[i,:,3],660.e3),valid
    def moment(p):
        return .5*(3*p[:,2]**2-1)
    actual = value@(moment(p)-moment(entry))
    for step in (1,2):
        meta = dict(code=code,case=case,step=10*step)
        change = []
        forcing = np.zeros(len(old))
        for i in range(0,50,step):
            here,z0,ok = point(i)
            before,z1,had = point(i+step)
            assert not (had&~ok).any()
            use = ok&(value>0)
            if not use.any():
                continue
            # Trapezoid weights for intervals with both endpoints available.
            dt = (had.astype(float)+float(i>0))*step*5.e6
            v = np.zeros((use.sum(),3))
            v[:,2] = (3*here[:,2]*value*dt)[use]
            q = functional(g,here[use],z0[use],v)
            solution = inner(q,x[i])
            if i%100==0:
                np.testing.assert_allclose(solution,direct(g,x[i],here[use],z0[use],v),atol=1.e-6)
            diff = value*(moment(here)-moment(before))
            mid = .5*(z0+z1)
            item = dict(**meta,age=10*i,change=diff.sum(),predicted=solution,
                        missing=diff[~had].sum(),baseTravel=diff[mid>=2500.e3].sum(),
                        lowTravel=diff[(mid>=1700.e3)&(mid<2500.e3)].sum(),
                        highTravel=diff[mid<1700.e3].sum(),warm=inner(q,heat[i]),
                        cold=inner(q,x[i]-heat[i]),zonal=(q[:,J].conj()*x[i,:,J]).real.sum(),
                        two=inner(q*(D==2),x[i]),long=inner(q*DEGREES,x[i]))
            for band in BANDS:
                item[band] = inner(q*select(g,band),x[i])
                item['hot_'+band] = inner(q*select(g,band),heat[i])
            if 200<=10*i<=360:
                scale = .5 if i in (20,36) else 1.
                j,xyz,depth,mass = source(tr,i,case,d)
                raw = parcels(g,q*select(g,'middle'),xyz,depth,mass)
                forcing[j] += scale*raw
                item['unlabelled'] = scale*(item['middle']-item['hot_middle']-raw.sum())
                if not oldonly or i>=25:
                    assert abs(item['unlabelled'])<1.e-5
            else:
                item['unlabelled'] = 0.
            change.append(item)
        summary = dict(**meta,actual=actual)
        for key in list(change[0])[len(meta)+1:]:
            summary[key] = sum(v[key] for v in change)
        np.testing.assert_allclose(actual,summary['change'],atol=1.e-5)
        np.testing.assert_allclose(summary['predicted'],sum(summary[k] for k in BANDS),atol=1.e-8)
        rows.append(summary)
        detail.extend(change)
        group,inv = np.unique(labels,axis=0,return_inverse=True)
        for (a1,b1,t),v in zip(group,np.bincount(inv,forcing),strict=True):
            if v:
                parts.append(dict(**meta,donor=a1,host=b1,age=t*50,contribution=v))
        print(code,case,step,actual,summary['predicted'],flush=True)
    save(OUT/case/(code+'-forcing.csv'),parts)


def main(code,case):
    a,g = Study(),Smooth()
    rows,detail = [],[]
    route(a,g,code,case,rows,detail)
    save(OUT/case/(code+'-lat.csv'),rows)
    save(OUT/case/(code+'-history.csv'),detail)


if __name__=='__main__':
    main(*sys.argv[1:])
