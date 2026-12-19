"""Verify the ledgers, terminal inventory, and depth of the returning markers."""
from wall262 import OUT,LIMIT,UNIT,np,save,test
from score262 import inputs,atl,read,observed,columns,MODELS,grid


def main():
    test()
    for name in MODELS:
        z,a,b = observed(name)
        print(name,columns(z,a+b)['atl'])
    rows,stats,contrast = [],[],[]
    scores = read(OUT/'scores.csv')
    assert len(scores)==20
    for meta in scores:
        key = '-'.join(meta[k] for k in 'code mode seed n sub count law'.split())
        log = np.genfromtxt(OUT/(key+'.csv'),delimiter=',',names=True)
        sub = int(meta['sub'])
        mode = meta['mode']
        np.testing.assert_allclose(log['age'],250-np.arange(1,250*sub+1)/sub)
        assert log['error'].max()<1.e-10 and log['gap'].min()>=0.
        np.testing.assert_allclose(log['tw'],log['cold_tw']+log['warm_tw'],atol=1.e-10)
        if mode in ('flux','limited','uniform'):
            np.testing.assert_allclose(log['tw'],15.)
        if mode!='flux':
            assert log['wall_K'].min()>=0.
        if mode=='limited':
            assert np.all(log['warm_tw'][log['wall_K']==0.]<=1.e-9)
        if mode=='fixed':
            np.testing.assert_allclose(log['wall_K'],1500.)
        total = log['tw'].sum()*UNIT/sub
        np.testing.assert_allclose(log['source'][-1],log['thermal'][-1]+log['export'][-1]+total)
        neg = log['wall_K']<0
        stats.append(dict(key=key,error=log['error'].max(),neg=neg.sum()/sub,
                          start=log['age'][neg].max(initial=-1),end=log['age'][neg].min(initial=251),
                          minimum=log['wall_K'].min(),mean=log['tw'].mean(),
                          peak=log['cold_tw'].max(),over=(log['cold_tw']>15.+1.e-9).sum()/sub))
        d = inputs(meta['code'])
        with np.load(OUT/(key+'.npz')) as f:
            p,z,ids,live,peak = (f[k] for k in ('pos','z','ids','live','maximum'))
            assert f['x'].shape==(50,50+int(meta['n']),528)
            assert np.all((live>=0)&(live<=1))
            assert np.all(peak<=LIMIT)
            assert len(np.unique(ids))==len(ids)
            np.testing.assert_allclose(np.linalg.norm(p,axis=1),1.,atol=1.e-9)
        m = d['mass'][ids]
        np.testing.assert_allclose(m.sum()+log['rock_exit'][-1],d['mass'].sum(),rtol=1.e-10)
        gap = (LIMIT-peak)/1.e3
        deep = (z>=1700.e3)&(z<2500.e3)
        assert np.all(peak[deep]>=z[deep])
        box = deep&atl(p)
        g = grid(int(meta['n']),meta['law'])
        loss = g.loads(p[deep],z[deep],m[deep]*(1.-live[deep]))
        background = loss[:,0].real.sum()/np.sqrt(4*np.pi)/1.e6
        anomaly = columns(g.z/1.e3,loss)['atl']
        contrast.append(dict(key=key,global_loss=background,atlantic_loss=background+anomaly,
                             relative_change=-anomaly))
        far = (d['donor'][ids]==902)&(d['host'][ids]==101)
        age = d['burial'][ids]
        for name,mask in [('world',deep),('box',box),('far',box&far),('else',box&~far)]:
            for cohort in [-1,0,50,100,150,200]:
                use = mask if cohort==-1 else mask&(age>=cohort)&(age<cohort+50)
                ret = use&(peak>=2500.e3)
                if not ret.any():
                    continue
                b = gap[ret]
                w = m[ret]
                order = np.argsort(b)
                q = b[order][np.searchsorted(np.cumsum(w[order]),w.sum()*np.array([.1,.5,.9]))]
                rows.append(dict(key=key,place=name,cohort=cohort,kg=m[use].sum(),returned=w.sum(),
                                 fraction=w.sum()/m[use].sum(),erased=1-np.average(live[use],weights=m[use]),
                                 p10=q[0],p50=q[1],p90=q[2],
                                 **{'within'+str(x):w[b<=x].sum()/w.sum() for x in (0,41,100,200,300)}))
    save(OUT/'contact.csv',rows)
    save(OUT/'ledger.csv',stats)
    save(OUT/'contrast.csv',contrast)
    bounds = read(OUT/'bounds.csv')
    assert len(bounds)==40
    for r in bounds:
        assert float(r['lowest'])<=float(r['atl'])+1.e-8
        for key in ('chambat','nakiboglu'):
            assert float(r[key])<=float(r[key+'_upper'])+1.e-8
    print(len(stats),'histories, maximum ledger error',max(s['error'] for s in stats))


if __name__=='__main__':
    main()
