"""Trace surviving parcels with exact entry positions and no label mixing."""
from run261 import OUT,data,np,save,R
from parcels244 import transport


def main():
    rows = []
    for name in ('local','earth'):
        key = f'{name}unmerged-open-stokes-1'
        source = data(name)
        at = np.load(OUT/(key+'.npy'))
        d = {k:v[at] for k,v in source.items()}
        entry,_ = transport(d)
        with np.load(OUT/(key+'.npz')) as f:
            p,z,m = f['pos'],f['z'],f['mass']
        lon = lambda a:np.degrees(np.arctan2(a[:,1],a[:,0]))
        lat = lambda a:np.degrees(np.arcsin(a[:,2].clip(-1,1)))
        def atl(a):
            return (lon(a)>=-60)&(lon(a)<0)&(lat(a)>=0)&(lat(a)<30)
        band = (z>=1700.e3)&(z<2500.e3)
        for pair in (None,(902,101),(926,301),(901,301)):
            for lo,hi in ((0,250),(100,125),(75,100),(50,75),(125,150)):
                take = band&(d['burial']>=lo)&(d['burial']<hi)
                if pair:
                    take &= (d['donor']==pair[0])&(d['host']==pair[1])
                if not take.any():
                    continue
                def mean(a):
                    return np.average(a[take],weights=m[take])
                def center(a):
                    q = (a[take].T@m[take])
                    return (q/np.linalg.norm(q))[None]
                old,new = center(entry),center(p)
                rows.append(dict(code=name,pair=pair[0] if pair else 'all',lo=lo,hi=hi,
                                 mass=m[take].sum(),initial=mean(atl(entry)),final=mean(atl(p)),
                                 atl_mass=m[take&atl(p)].sum(),age=mean(d['burial']),
                                 lon0=lon(old)[0],lat0=lat(old)[0],lon1=lon(new)[0],lat1=lat(new)[0],
                                 drift=mean(np.arccos((entry*p).sum(1).clip(-1,1))*(R-z)/1.e3)))
    save(OUT/'trace.csv',rows)


if __name__=='__main__':
    main()
