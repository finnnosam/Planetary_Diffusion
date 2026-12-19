"""Compare the same dated supply cohorts with present density at their entry directions."""
from common263 import Compare,KEYS,CODES,OUT,path,inputs,save,np,W,D,mf
from parcels244 import transport


def main():
    c = Compare()
    corr,travel,peak = [],[],[]
    centers = np.arange(700,2851,100)
    maps = {}
    for key in KEYS:
        z,edge,x = c.data[key]
        # 200 km moving windows, native layer overlap at the ends.
        share = np.maximum(0.,np.minimum(centers[:,None]+100,edge[1:])-
                           np.maximum(centers[:,None]-100,edge[:-1]))/np.diff(edge)
        maps[key] = (share@x)/1.e6
    for code in CODES:
        d = inputs(code)
        xyz,_ = transport(d)
        t = d['burial']
        with np.load(path(code)) as f:
            ids,z,live,mx,pos = [f[k] for k in ('ids','z','live','maximum','pos')]
        with np.load(OUT/(code+'.npz')) as f:
            res = f['res'][ids]
        pair = (d['donor']==902)&(d['host']==101)
        for region,use in [('global',t>=0),('far',pair),('other',~pair)]:
            for lo in range(0,250,25):
                take = use&(t>=lo)&(t<lo+25)
                if not take.any():
                    continue
                here = take[ids]
                w = d['mass'][ids[here]]
                def avg(a):
                    return np.average(a[here],weights=w)
                passed = mx>=2500.e3
                y = res[:,1:3].sum(1)
                move = np.rad2deg(np.arccos((xyz[ids]*pos).sum(1).clip(-1,1)))
                crossed = here&(mx>=1700.e3)
                onway = np.average(y[crossed],weights=d['mass'][ids[crossed]]) if crossed.any() else 0.
                travel.append(dict(code=code,region=region,lo=lo,birth=avg(t[ids]),depth=avg(z)*.001,
                                   deepest=avg(mx)*.001,passed=avg(passed),lost=1-avg(live),res=avg(y),
                                   crossed=avg(mx>=1700.e3),res_crossed=onway,angle=avg(move)))
                for direction,location in [('trench',d['pos']),('entry',xyz)]:
                    a = mf.point_alm(location[take],d['mass'][take]/d['mass'][take].sum(),31)
                    for low,high in [(2,8),(9,20),(2,20)]:
                        weight = W*(D>=low)*(D<=high)
                        for key,b in maps.items():
                            match = (b@(weight*a.conj())).real
                            similarity = match/np.sqrt((abs(b)**2@weight)*(abs(a)**2@weight))
                            meta = dict(code=code,region=region,lo=lo,location=direction,low=low,high=high,key=key)
                            peak.append(dict(**meta,best=centers[np.argmax(similarity)],strength=similarity.max(),
                                             amplitude=match.max(),where=centers[np.argmax(match)]))
                            for depth,v,q in zip(centers,similarity,match):
                                corr.append(dict(**meta,depth=depth,cosine=v,anomaly=q))
    for name,rows in dict(travel=travel,peak=peak,correlation=corr).items():
        save(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
