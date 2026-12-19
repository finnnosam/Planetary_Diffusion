"""Fixed signed seismic forcing with model-derived and seismic-derived resistance."""
from pulse264 import OUT,np,save,path,J,FACTOR
from score264 import model,NORM
from common263 import native,MODELS,Compare
from budget232 import metrics


def main():
    rows = []
    c = Compare()
    g = model('original')
    edge = np.r_[np.arange(300,2800,50),np.linspace(2800,2891,10)]
    for name in MODELS:
        z,edges,y = native(name)
        y = y.copy()
        y[:,0] = 0.
        frac = np.maximum(0,np.minimum(edge[1:,None],edges[1:])-np.maximum(edge[:-1,None],edges[:-1]))/np.diff(edges)
        x = frac@y
        np.testing.assert_allclose(x.sum(0),y.sum(0),atol=.0001)
        def add(key,n,h,flow):
            a = metrics(n,h)
            rows.append(dict(model=name,key=key,chambat=a['chambat_VR'],nakiboglu=a['nakiboglu_VR'],
                             zonal=n[J].real/NORM,long=a['long_m'],whole=a['rms'],flow=flow))
        a = c.expand(z,y)
        add('native',c.k.geoid(a),c.k.surface(a)[0]/3300,FACTOR*c.op.coefficients(a)[c.at,1,J].real)
        add('radial',g.k.geoid(x),g.k.surface(x)[0]/3300,FACTOR*g.op.coefficients(x)[47:49,1,J].real.mean())
        for case in ('full','normalized'):
            s = model(case).op.s
            for supply in ('seismic','local','earth'):
                if supply=='seismic':
                    load = x
                else:
                    with np.load(OUT/'full'/path(supply).name) as f:
                        load = f['x'][0]
                delta,_ = s.viscosity(load,mode=case)
                q = s.solve(x,delta)
                n,h = g.k.geoid(x),g.k.surface(x)[0]/3300
                n[s.low],h[s.low] = q['geoid'],q['h']
                add(case+'-'+supply,n,h,FACTOR*q['velocity'][47:49,1,J].real.mean())
    save(OUT/'seismic.csv',rows)


if __name__=='__main__':
    main()
