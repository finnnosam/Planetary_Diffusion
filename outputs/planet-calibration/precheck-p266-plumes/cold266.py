"""Relative density and absolute material at the deep sites by burial and plate."""
from audit266 import Audit,BOXES,DEGREES,OUT,CODES,np,save,events,open_case,mf,regions,W
from pulse264 import R
from wall262 import LIMIT


def analyze(a,code,rows,details):
    g = a.g
    d = events(code)
    path,split,_ = open_case(code,'control')
    with np.load(path) as f:
        take = (f['z']>=1700.e3)&(f['z']<2500.e3)
        ids,p,z,live,peak = [f[k][take] for k in ('ids','pos','z','live','maximum')]
        x = f['x'][0]
    birth = d['pos'][ids]
    r = mf.SlabRecord()
    theta = 660.e3*r.cd/(R*r.sd)
    entry = birth*np.cos(theta)+d['direction'][ids]*np.sin(theta)
    m = d['mass'][ids]
    age = d['burial'][ids]
    j = g.index(z)
    weight = m*live*g.factor[j]/g.r[j]**2/800.e3
    pair = d['donor'][ids].astype(int)*100000+d['host'][ids].astype(int)
    old = age>=250
    back = peak>=2500.e3
    band = (g.z>=1700.e3)&(g.z<2500.e3)
    load = (x-split[0,0])[band].sum(0)/800.e3
    for key,mask in regions().items():
        kernel = (mask.conj()/W)*DEGREES
        def project(q):
            return weight*mf.synthesis(kernel,31,q)
        b,e,y = map(project,(birth,entry,p))
        np.testing.assert_allclose(y.sum(),(mask[DEGREES]@load[DEGREES]).real,atol=1.e-6)
        west,south = BOXES[key]
        def inside(pos):
            lon = np.rad2deg(np.arctan2(pos[:,1],pos[:,0]))
            lat = np.rad2deg(np.arcsin(np.clip(pos[:,2],-1.,1.)))
            return (lon>=west)&(lon<west+60)&(lat>=south)&(lat<south+30)
        current,origin = inside(p),inside(entry)
        for label,t in [('oldBack',old&back),('oldOther',old&~back),('youngBack',~old&back),
                        ('youngOther',~old&~back),('young',~old),('old',old)]:
            within = t&current
            def kg(use):
                return (m[use]*live[use]).sum()/1.e20
            rows.append(dict(code=code,region=key,group=label,birth=b[t].sum(),entry=e[t].sum(),now=y[t].sum(),
                    startInside=kg(t&origin),endInside=kg(within),incoming=kg(within&~origin),
                    retained=kg(within)/kg(t),survival=kg(within)*1.e20/m[within].sum() if within.any() else '',
                    gap=np.average(LIMIT-peak[within],weights=m[within]*live[within])/1000 if kg(within) else ''))
        # The earlier archive has no plate IDs. Report its age bins separately.
        assert (pair[old]==-100001).all() and (pair[~old]<10**10).all()
        dated = np.where(old,-1,pair+10**10*(age.astype(int)//50))
        for bins,label in [(age.astype(int)//50*50,'age'),(pair,'pair'),(dated,'dated')]:
            vals,inv = np.unique(bins,return_inverse=True)
            def agg(v):
                return np.bincount(inv,weights=v)
            np.testing.assert_allclose(agg(y).sum(),y.sum(),atol=1.e-6)
            for val,mass,first,mid,last,start,end in zip(vals,agg(m*live),agg(b),agg(e),agg(y),
                                                         agg(m*live*origin),agg(m*live*current)):
                if mass==0 or (label=='dated' and val<0):
                    continue
                details.append(dict(code=code,region=key,unit=label,
                    age=val if label=='age' else (val//10**10*50 if label=='dated' else -1),
                    pair=val%10**10 if label=='dated' else (val if label=='pair' else -1),
                    birth=first,entry=mid,now=last,change=last-mid,kg=mass,startInside=start,endInside=end))


if __name__=='__main__':
    a = Audit()
    rows,details = [],[]
    for code in CODES:
        analyze(a,code,rows,details)
    save(OUT/'travel.csv',rows)
    save(OUT/'groups.csv',details)
