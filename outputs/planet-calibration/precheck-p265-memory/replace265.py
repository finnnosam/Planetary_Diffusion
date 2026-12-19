"""All depth combinations on a fixed operator, without regional fitting."""
from audit265 import Audit,CODES,OUT,BANDS,np,file,J,save
from pulse264 import D


def main():
    a = Audit()
    g = a.g
    modes = dict(zonal=np.arange(len(D))==J,long=(D>=2)&(D<=8),full=D>0)
    rows = []
    for code in CODES:
        with np.load(file(code,500)) as f:
            x = f['x'][0]
        for key,y in a.obs.items():
            for j in range(2**len(BANDS)):
                labels = [k for i,k in enumerate(BANDS) if j&(1<<i)]
                layers = np.zeros(len(x),bool)
                for k in labels:
                    lo,hi = BANDS[k]
                    layers |= (g.z>=1000*lo)&(g.z<1000*hi)
                for mode,take in modes.items():
                    v = np.where(layers[:,None]&take,y,x)
                    np.testing.assert_array_equal(v[:,0],x[:,0])
                    if mode=='full' and layers.all():
                        np.testing.assert_array_equal(v[:,1:],y[:,1:])
                    r = a.score(v)
                    if mode=='zonal':
                        flow = r['flow']
                    np.testing.assert_allclose(r['flow'],flow,atol=1.e-8)
                    ok = (r['flow']>0 and min(r['chambat'],r['nakiboglu'])>=.5 and
                          all(150<=r[k]<=300 for k in ('long','whole')))
                    rows.append(dict(code=code,model=key,bands='-'.join(labels) or 'none',
                                     mode=mode,**r,passed=int(ok)))
    save(OUT/'replace.csv',rows)


if __name__=='__main__':
    main()
