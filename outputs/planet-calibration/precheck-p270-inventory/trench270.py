"""Match the Izanagi sources of today's basal maxima to dated trench samples."""
from inventory270 import CODES, load, OUT, np, save, read, file, shell, weights
from compare234 import trench_geometry
from coverage269 import nearest


def peak(code,rows):
    row, = [r for r in rows if r['case']=='coupled' and r['code']==code and
            r['ma']=='0' and r['lo']=='2800']
    x,y = np.deg2rad([float(row['lon']),float(row['lat'])])
    return np.array([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)])


def match(code,p,e,rows,detail):
    d,a,v = load(code,file(code,'coupled'))
    i = v['z']>=2800.e3
    ids = v['ids'][i]
    poly = np.arange(16)*2.+1
    w = np.polynomial.legendre.legval(v['pos'][i]@p,poly)**2/256.
    rock = weights(v['z'][i],d['mass'][ids],a[ids])[0]
    part = w*rock/shell(2800,2891)
    ages = d['burial'][ids]
    sel = (d['donor'][ids]==926)&(ages>=50)&(ages<100)
    j = ids[sel]
    value = part[sel]
    idx = np.full(len(j),-1,int)
    dist = np.empty(len(j))
    for t in np.unique(d['burial'][j]):
        h = d['burial'][j]==t
        ref = np.flatnonzero((e['burial']==t)&(e['donor']==926))
        assert len(ref)
        idx[h],dist[h] = nearest(d['pos'][j[h]],e,ref)
    assert np.all(idx>=0)
    dot = np.sum(e['direction'][idx]*d['direction'][j],axis=1)
    def avg(x,mask):
        return np.average(x[mask],weights=value[mask])
    for label,mask in [('all',j>=0),('within100km',dist<=100),('samePair',d['host'][j]==e['host'][idx]),
                       ('samePair100km',(d['host'][j]==e['host'][idx])&(dist<=100))]:
        rows.append(dict(code=code,group=label,total=part.sum(),portion=value[mask].sum(),
            meanKm=avg(dist,mask),age=avg(d['burial'][j],mask),speed=avg(d['speed'][j],mask)*1000,
            refSpeed=avg(e['speed'][idx],mask)*1000,opposed=avg(dot<0,mask),
            known=avg(np.isfinite(e['age'][idx]),mask)))
    key = np.column_stack((d['burial'][j],d['host'][j],e['host'][idx]))
    for t,b,c in np.unique(key,axis=0):
        mask = (key==[t,b,c]).all(1)
        use = np.flatnonzero(mask)
        k = use[value[use].argmax()]
        detail.append(dict(code=code,ma=t,host=b,reference=c,portion=value[mask].sum(),
            meanKm=avg(dist,mask),sample=j[k],km=dist[k],speed=d['speed'][j[k]]*1000,
            refSpeed=e['speed'][idx[k]]*1000,refAge=e['age'][idx[k]]))


if __name__=='__main__':
    e = trench_geometry()
    rows,detail = [],[]
    for code in CODES:
        match(code,peak(code,read(OUT/'resolved.csv')),e,rows,detail)
    save(OUT/'matches.csv',rows)
    save(OUT/'dates.csv',detail)
