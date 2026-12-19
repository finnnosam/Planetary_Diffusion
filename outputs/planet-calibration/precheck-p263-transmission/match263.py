"""Match identical burial events across resistance interventions."""
from common263 import CODES,PRIOR,OUT,inputs,np,atl,save
from variants263 import NAMES,directory
from parcels244 import transport


def state(file,d):
    n = len(d['mass'])
    s = np.zeros(n,int)
    m = np.zeros(n)
    with np.load(file) as f:
        i,z = f['ids'],f['z']
        m[i] = d['mass'][i]*f['live']
        inside = atl(f['pos'])
        deep = (z>=1700.e3)&(z<2500.e3)
        s[i] = np.where(deep,3+2*inside+(f['maximum']>=2500.e3),1+(z>=2500.e3))
    return s,m


def main():
    rows = []
    for code in CODES:
        d = inputs(code)
        t = d['burial']
        old,_ = transport(d)
        pair = (d['donor']==902)&(d['host']==101)
        for name in NAMES[1:]:
            for file in sorted(directory(name).glob(code+'-limited-262-*-*-2048-open.npz')):
                a,ma = state(PRIOR/file.name,d)
                b,mb = state(file,d)
                n = int(file.stem.split('-')[3])
                for tag,group in [('all',t>=0),('far',pair),('entrant',pair&~atl(old))]:
                    for direction,src,dst,mass in [('origin',a,b,mb),('outcome',b,a,ma)]:
                        for number,status in [(5,'first'),(6,'return')]:
                            use = group&(dst==number)
                            w = mass[use]
                            if not w.sum():
                                continue
                            f = np.bincount(src[use],weights=w,minlength=7)/w.sum()
                            np.testing.assert_allclose(f.sum(),1.)
                            labels = ['export','upper','base','outside_first','outside_return','inside_first','inside_return']
                            rows.append(dict(code=code,name=name,n=n,group=tag,direction=direction,status=status,
                                kg=w.sum()/1.e19,age=np.average(t[use],weights=w),**dict(zip(labels,f))))
    save(OUT/'matching.csv',rows)


if __name__=='__main__':
    main()
