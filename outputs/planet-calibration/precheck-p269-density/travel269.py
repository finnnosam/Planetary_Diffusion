"""Fixed-depth attribution of subsequent lateral motion. No re-integration."""
from base269 import np,Study,Smooth,OUT,save,file,CODES,supply,prod,rms
from modes269 import I


def ceiling(code,s,g,x,p,z,m,history):
    # Feasible mixtures over disjoint groups. Bound the best possible
    # reduction using the exact support function of each simplex.
    columns,groups = [],[]
    for level,(seen,_) in history.items():
        for up in (False,True):
            j = seen&((z<level*1.e3)==up)
            if level==1700:
                j &= ~history[2500][0]
            if not j.any():
                continue
            a = p[j]
            start = len(columns)
            old = g.k.geoid(g.loads(a,z[j],m[j]))
            columns.append(old*0)
            for cut,(hit,at) in history.items():
                if cut>level:
                    continue
                assert hit[j].all()
                b = at[j]
                lon = np.arctan2(b[:,1],b[:,0])
                r = np.hypot(a[:,0],a[:,1])
                west = np.column_stack([r*np.cos(lon),r*np.sin(lon),a[:,2]])
                for q in (west,b):
                    columns.append(g.k.geoid(g.loads(q,z[j],m[j]))-old)
            groups.append(slice(start,len(columns)))
    a = np.array(columns)
    gram = np.array([[prod(i,j) for i in a] for j in a])
    step = 1./np.linalg.eigvalsh(gram)[-1]
    n = g.k.geoid(x)
    for name,ref in s.refs.items():
        norm = prod(ref,ref)
        v = np.array([prod(i,ref-n) for i in a])
        w = np.zeros(len(v))
        for j in groups:
            w[j.start] = 1.
        y = w.copy()
        for it in range(1,20001):
            prev = w
            w = y+step*(v-gram@y)
            for j in groups:
                desc = np.sort(w[j])[::-1]
                threshold = ((np.cumsum(desc)-1)/np.arange(1,len(desc)+1)).max()
                w[j] = np.maximum(0.,w[j]-threshold)
            grad = 2*(v-gram@w)/norm
            gap = sum(grad[j].max() for j in groups)-grad@w
            if gap<1.e-8:
                break
            y = w+(it-1)/(it+2)*(w-prev)
        np.testing.assert_allclose([w[j].sum() for j in groups],1.,atol=1.e-12)
        err = ref-n-w@a
        fit = 1-prod(err,err)/norm
        assert -1.e-12<=gap<1.e-6
        yield dict(code=code,ref=name,groups=len(groups),options=len(v),fit=fit,upper=fit+gap,gap=gap)


def compare(code,s,g,rows):
    path = file(code,'coupled')
    d = supply(code,500)
    with np.load(path) as f:
        p,z,ids,live,x = (f[k] for k in ('pos','z','ids','live','x'))
    x = x[0]
    tr = np.load(path.parent/(code+'-all.npy'),mmap_mode='r')
    m = live*d['mass'][ids]
    np.testing.assert_allclose(tr[0,ids,:3],p,atol=1.e-7)
    history = {}
    for level in [1700,2500]:
        at = p.copy()
        seen = np.zeros(len(z),bool)
        for frame in tr[::-1]:
            j = (~seen)&(frame[ids,3]>=level*1.e3)
            seen |= j
            at[j] = frame[ids[j],:3]
        at /= np.linalg.norm(at,axis=1)[:,None]
        history[level] = seen,at
        for source in ('all','return','resident'):
            use = seen.copy()
            if source=='return':
                use &= z<level*1.e3
            if source=='resident':
                use &= z>=level*1.e3
            a,b = p[use],at[use]
            old = g.loads(a,z[use],m[use])
            lon = np.arctan2(b[:,1],b[:,0])
            new = np.sqrt(np.maximum(0,1.-a[:,2]**2))
            west = np.column_stack([new*np.cos(lon),new*np.sin(lon),a[:,2]])
            for label,q in [('longitude',west),('position',b)]:
                change = g.loads(q,z[use],m[use])-old
                y = x+change
                deep = (g.z>=1700.e3)
                n = g.k.geoid(y)
                meta = dict(code=code,level=level,source=source,reset=label,n=len(a))
                stats = {}
                for name,ref in s.obs.items():
                    yy = y[deep].sum(0)
                    rr = ref[deep].sum(0)
                    stats[name] = prod(yy,rr)/(rms(yy)*rms(rr))
                rows.append(dict(**meta,**s.score(y),**stats,real=n[I].real,imag=n[I].imag,
                                 sector=y[deep,I].sum().real/1.e6))
    return list(ceiling(code,s,g,x,p,z,m,history))


if __name__=='__main__':
    s,g,rows,bounds = Study(),Smooth(),[],[]
    for code in CODES:
        bounds.extend(compare(code,s,g,rows))
    save(OUT/'travel.csv',rows)
    save(OUT/'bounds.csv',bounds)
