"""Isolate the sectoral signal and the contribution from lateral transport."""
from base269 import np,mf,Smooth,Study,prod,save,file,supply,OUT,CODES
from identity268 import identity

I = mf.alm_index(2,2,31)
BANDS = [(300,650),(650,1350),(1350,1700),(1700,2500),(2500,2891)]


def components(s,g,x,code,rows,terms):
    k = g.k.geoid_kernels()[0][2]
    f = g.k.geoid_kernels(True,3300.)[0][2]
    ref = s.refs['chambat']
    for m in range(3):
        j = mf.alm_index(2,m,31)
        w = (1 if m==0 else 2)/(4*np.pi*prod(ref,ref))
        a,b = k@x[:,j],f@x[:,j]
        q = ref[j]
        for lo,hi in BANDS:
            take = (g.z>=lo*1000)&(g.z<hi*1000)
            p = x[take,j]
            y = p.sum()/((hi-lo)*1.e3)
            rows.append(dict(code=code,m=m,depth=lo,real=y.real,imag=y.imag,
                             coherence=abs(p.sum())/abs(p).sum(),bare=(k[take]@p).real,
                             full=(f[take]@p).real))
        terms.append(dict(code=code,m=m,observed=q.real,observedI=q.imag,bare=a.real,bareI=a.imag,
                          full=b.real,fullI=b.imag,delta=w*(abs(a-q)**2-abs(b-q)**2)))


def lateral(g,code,x,rows,groups):
    from influence268 import parcels
    d = supply(code,500)
    path = file(code,'coupled')
    with np.load(path) as a:
        p,z,ids,live,hp,hz,hm = [a[k] for k in ('pos','z','ids','live','hp','hz','hm')]
    m = live*d['mass'][ids]
    age = d['burial'][ids]
    # Hold modern depth and live mass fixed. Follow the same final particles.
    entering = mf.SlabRecord()
    angle = 660.e3*entering.cd/(6371.e3*entering.sd)
    entry = d['pos'][ids]*np.cos(angle)+d['direction'][ids]*np.sin(angle)
    at = p.copy()
    seen = np.zeros(len(z),bool)
    tr = np.load(path.parent/(code+'-all.npy'),mmap_mode='r')
    for snapshot in tr[::-1]:
        mask = ~seen&(snapshot[ids,3]>=1700.e3)
        at[mask] = snapshot[ids[mask],:3]
        seen |= mask
    at /= np.linalg.norm(at,axis=1)[:,None]
    f = np.zeros_like(x)
    f[g.z>=1700.e3,I] = .5
    # l=2,m=2 real density integral over shells below 1700 km, in 10^6 kg/m².
    current = parcels(g,f,p,z,m)/1.e6
    before = parcels(g,f,entry,z,m)/1.e6
    mid = parcels(g,f,at,z,m)/1.e6
    warm = parcels(g,f,hp,hz,-hm).sum()/1.e6
    total = x[g.z>=1700.e3,I].real.sum()/1.e6
    np.testing.assert_allclose(total,warm+current.sum(),atol=1.e-7)
    for low in range(0,500,50):
        take = (age>=low)&(age<low+50)
        rows.append(dict(code=code,age=low,entry=before[take].sum(),first=mid[take].sum(),
                         now=current[take].sum(),unseen=abs(current[take&~seen]).sum()))
    rows.append(dict(code=code,age='warm',entry='',first='',now=warm,unseen=''))
    a,b = identity(d)
    keys,inv = np.unique(np.column_stack([a[ids],b[ids],age//50]),axis=0,return_inverse=True)
    for (i,j,t),u,v,w in zip(keys,*[np.bincount(inv,h) for h in (before,mid,current)]):
        groups.append(dict(code=code,slab=int(i),over=int(j),age=int(50*t),entry=u,first=v,now=w,shift=w-v))


def main():
    s,g = Study(),Smooth()
    rows,terms,paths,pairs = [],[],[],[]
    for code,x in s.obs.items():
        components(s,g,x,code,rows,terms)
    for code in CODES:
        with np.load(file(code,'coupled')) as a:
            x = a['x'][0]
        components(s,g,x,code,rows,terms)
        lateral(g,code,x,paths,pairs)
    for name,table in [('modes',rows),('terms',terms),('paths',paths),('pairs',pairs)]:
        save(OUT/(name+'.csv'),table)


if __name__=='__main__':
    main()
