"""Test temporal aliasing and convergence selection at identical mantle depths."""
from base273 import (OUT, E3, np, mf, coords, read, save, samples, fields,
                     STAGES, DEPTH, CUTOFF, TIMES)
from basins273 import FOCUS, groups, prepare, weights

DATES = TIMES[:-1]
ALL = (DATES[:,None]+np.arange(-2,3)).ravel()


def source(model):
    if model=='M19':
        return samples(E3/'trenches.npz',E3/'ages.npz',ALL)
    return samples(OUT/(model.replace('-aligned','')+'-annual'+
                        ('-aligned' if model.endswith('-aligned') else '')+'.npz'),times=ALL)


def mask_summary(model,d):
    rows = []
    for t in ALL:
        for group,selection in [('all',True),('Farallon',d['donor']==902),
                                ('Farallon101',(d['donor']==902)&(d['host']==101)),
                                ('Tethys',groups(d['donor'])=='Tethys')]:
            i = (d['t']==t)&selection
            j = i&(d['speed']>CUTOFF)
            known = j&np.isfinite(d['age'])
            arc = d['length']
            area = arc*d['speed']
            rows.append(dict(model=model,t=t,group=group,resolved=arc[i].sum(),
                        converging=arc[i&(d['speed']>0)].sum(),filtered=arc[j].sum(),
                        km2=area[j].sum(),knownKm2=area[known].sum() if model=='M19' else '',
                        speed=area[j].sum()/arc[j].sum() if j.any() else '',
                        meanAge=np.average(d['age'][known],weights=area[known]) if known.any() else ''))
    return rows


def main():
    names,a = fields()
    a = a[[names.index(k) for k in FOCUS]]
    summaries,coverage,raw = [],[],[]
    original = read(OUT/'shares.csv')
    for model in ['M19','S12','S12-aligned','M22','M22-aligned']:
        d = source(model)
        print(model,flush=True)
        coverage.extend(mask_summary(model,d))
        j,cos,xyz = prepare(d)
        g = groups(d['donor'])
        # Work in band means. Annual samples never enter the simulations.
        for label,(lo,hi,early,late) in STAGES.items():
            field = a[:,(DEPTH>=lo)&(DEPTH<=hi)].mean(1)
            v = np.stack([mf.synthesis(b,31,xyz)[j] for b in field])
            focus = 'Farallon' if label=='deep' else 'Tethys'
            for threshold in [CUTOFF,0.,-np.inf]:
                w = weights(d,j,cos,d['speed']>threshold,'cells')
                wgt = v*w
                total = np.stack([wgt[:,d['t']==t].sum(1) for t in ALL])
                share = np.stack([wgt[:,(d['t']==t)&(g==focus)].sum(1) for t in ALL])
                if threshold==CUTOFF:
                    raw.extend(dict(model=model,band=label,t=t,**dict(zip(FOCUS,line)))
                               for t,line in zip(ALL,total))
                for radius in [0,2]:
                    def smooth(x):
                        return x.reshape(len(DATES),5,-1)[:,2-radius:3+radius].mean(1)
                    def diff(x):
                        return x[np.isin(DATES,early)].mean(0)-x[np.isin(DATES,late)].mean(0)
                    y = smooth(total)
                    target = diff(smooth(share))
                    if radius==0 and threshold==CUTOFF:
                        saved, = [r for r in original if r['model']==model and r['mode']=='cells'
                                  and r['group']==focus and r['band']==label]
                        np.testing.assert_allclose(target,[float(saved[k]) for k in FOCUS],atol=1.e-8)
                    for key,peak,value,part in zip(FOCUS,DATES[y.argmax(0)],diff(y),target):
                        summaries.append(dict(model=model,band=label,threshold=threshold,radius=radius,
                                         field=key,bandPeak=peak,delta=value,group=focus,share=part))
    save(OUT/'coverage.csv',coverage)
    save(OUT/'annual.csv',summaries)
    save(OUT/'dates.csv',raw)


if __name__=='__main__':
    main()
