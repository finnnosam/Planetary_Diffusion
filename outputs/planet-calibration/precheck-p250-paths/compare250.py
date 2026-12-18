"""Observe every dynamic history with identical regional and spectral operators."""
from path250 import OUT, read, save
from compare249 import regions, load, references, compare, band, kernels, metrics, places, compare_depth


def main():
    results,seismic,motion,checks = [],[],[],[]
    refs = {(lo,hi):list(references(lo,hi)) for lo,hi in ((1000,1700),(1700,2500))}
    for file in sorted(OUT.glob('*/final.npz')):
        dest = file.parent
        name,mode,n,degree = dest.name.split('-')
        info = dict(source=name,mode=mode,n=n,degree=degree)
        v = load(dest)
        r,x = v['r'],v['x']
        a,h,s = v['y']
        d = compare_depth(s)[0]
        results.append(dict(**info,**metrics(a,h),**places(a),**regions(r,x),
                            cap_km=d['cap_km'],cap_corr=d['cap_corr']))
        k = kernels('sh08',tuple(r))[1]
        for (top,base),models in refs.items():
            field = band(k,x,top,base)
            for model,kind,o in models:
                for lo,hi in [(2,2),(4,4),(2,8)]:
                    seismic.append(dict(**info,top=top,model=model,kind=kind,lo=lo,hi=hi,**compare(field,o,lo,hi)))
        log = read(dest/'budget.csv')
        assert len(log)==250
        checks.append(dict(**info,**{k:max(float(row[k]) for row in log) for k in ('thermal','volume')},
                           paid=log[-1]['paid'],export=log[-1]['export'],area=log[-1]['area']))
        for row in read(dest/'motion.csv'):
            motion.append(dict(**info,**row))
    for key,table in [('results',results),('seismic',seismic),('motion',motion),('checks',checks)]:
        if table:
            save(OUT/(key+'.csv'),table)


if __name__=='__main__':
    main()
