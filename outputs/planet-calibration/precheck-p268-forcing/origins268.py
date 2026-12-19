"""How old cold material contributes to today's middle-band zonal forcing."""
from history268 import OUT,CODES,CASES,sys,supply,np,file,save,R,J,Smooth,Study
from area267 import mf
from identity268 import identity
from influence268 import parcels
from modern268 import select


def origin(a,g,code,case,d,rows):
    with np.load(file(code,case)) as f:
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
        x = f['x'][0]
    age = d['burial'][ids]
    donor,host = (q[ids] for q in d['labels'])
    m = live*d['mass'][ids]
    loc = d['pos'][ids]
    rec = mf.SlabRecord()
    theta = 660.e3*rec.cd/(R*rec.sd)
    entry = loc*np.cos(theta)+d['direction'][ids]*np.sin(theta)
    entry[peak==0] = p[peak==0]
    f = np.zeros_like(x)
    f[:,J] = a.flow
    f *= select(g,'middle')
    now,birth,arrival = [parcels(g,f,v,z,m) for v in (p,loc,entry)]
    # Isolate depth weighting by moving each mass to the pole and normalizing
    # with the exact degree-two Legendre factor along the path.
    polar = np.zeros_like(p)
    polar[:,2] = 1.
    value = parcels(g,f,polar,z,m)
    np.testing.assert_allclose(now,value*(3*p[:,2]**2-1)*.5,atol=1.e-9)
    assert np.min(value)>-1.e-10
    seen = (z>=650.e3)&(z<1700.e3)
    category = np.select([peak==0,peak<1700.e3,peak<2500.e3],['attached','shallow','deep'],'base')
    for group,sel in [('pre250',age>=250),('0to50',age<50),('50to250',(age>=50)&(age<250)),
                      ('old902',(age>=250)&(donor==902)&(host==101)),
                      ('recent201',(age<50)&(host==201)&np.isin(donor,[902,911]))]:
        for source in ['all','attached','shallow','deep','base']:
            mask = sel if source=='all' else sel&(category==source)
            b = mask&seen
            rows.append(dict(code=code,case=case,group=group,source=source,
                birth=birth[mask].sum(),entry=arrival[mask].sum(),now=now[mask].sum(),
                pole=value[mask].sum(),kg=m[b].sum(),parent=d['mass'][ids[b]].sum(),
                equatorial=m[b&(np.abs(p[:,2])<.5)].sum(),count=b.sum()))


def main(cases):
    a,g = Study(),Smooth()
    rows = []
    for code in CODES:
        d = supply(code,500)
        d['labels'] = identity(d)
        for case in cases:
            origin(a,g,code,case,d,rows)
    save(OUT/'origin.csv',rows)


if __name__=='__main__':
    main(sys.argv[1:] or CASES)
