"""Decompose the fixed-normalization contrast and check present geographic boxes."""
from base273 import (OUT, PREV, np, mf, CODES, W, D, read, save, samples, reference,
                     Study, STAGES, DEPTH, CUTOFF, sys)
from basins273 import prepare, weights
from earth272 import region

LOW = (D>=2)&(D<=8)


def masks():
    _,_,old,young = STAGES['deep']
    masks = {}
    for model in ('M19','M22','S12','S12-aligned','M22-aligned'):
        d = reference() if model=='M19' else samples(OUT/f'{model}.npz')
        j,cos,xyz = prepare(d)
        w = weights(d,j,cos,d['speed']>CUTOFF,'cells')
        for name,dates in [('old',old),('young',young)]:
            for group,select in [('all',True),('Farallon',d['donor']==902),
                                 ('NorthAmerica',(d['donor']==902)&(d['host']==101))]:
                use = np.isin(d['t'],dates)&select
                mass = np.bincount(j,w*use,minlength=len(xyz))/len(dates)
                masks[model,group,name] = mf.point_alm(xyz,mass,31).conj()*W
    return masks


def main(split):
    study = Study()
    project = masks()
    shares = read(OUT/'shares.csv')
    plates,blocks,filters = [],[],[]
    def boxes(field,part,x):
        for band,(lo,hi,*_) in STAGES.items():
            take = (study.g.z>=1000*(lo-50))&(study.g.z<1000*(hi+50))
            y = x[take].sum(0)*LOW/(1000*(hi-lo+100))
            for west in range(-110,-30,20):
                rho = (y@region(west,west+20,30,50)).real
                blocks.append(dict(field=field,part=part,band=band,west=west,density=rho))
    def sensitivity(field,part,x,base):
        for lmax in [8,16,24]:
            select = (D>=2)&(D<=lmax)
            scale = np.sqrt(abs((layers@base)*select)**2@W/(4*np.pi))
            y = ((layers@x)*select/scale[:,None]).mean(0)
            for model in ('M19','S12','M22'):
                difference = project[model,'Farallon','old']-project[model,'Farallon','young']
                filters.append(dict(field=field,part=part,lmax=lmax,model=model,delta=(y@difference).real))
    lo,hi,*_ = STAGES['deep']
    centres = DEPTH[(DEPTH>=lo)&(DEPTH<=hi)]
    layers = np.abs(study.g.z[None,:]/1000-centres[:,None])<50
    for key,x in study.obs.items():
        boxes(key,'total',x)
        sensitivity(key,'total',x,x)
    for n in (48,56):
        for code in CODES:
            field = f'{code}-superbee-{n}'
            with np.load(OUT/f'{code}-{n}.npz') as f:
                parts = dict(f)
            with np.load(PREV/'superbee'/f'{code}-exchange-{n}-52.npz') as f:
                total = f['x'][0]
            np.testing.assert_allclose(sum(parts.values()),total,rtol=1.e-10,atol=1.e-6)
            if split and n==48:
                with np.load(OUT/f'{code}-48-split.npz') as f:
                    parts.update({key:f[key] for key in ('known','missing','distant','recent')})
                np.testing.assert_allclose(parts['known']+parts['missing']+parts['distant'],
                                           parts['far100'],atol=1.e-6,rtol=1.e-10)
                parts['farRest'] = parts['farOther']-parts['recent']
            rms = np.sqrt(abs((layers@total)*LOW)**2@W/(4*np.pi))
            for key,x in dict(total=total,**parts).items():
                boxes(field,key,x)
                sensitivity(field,key,x,total)
                y = ((layers@x)*LOW/rms[:,None]).mean(0)
                for (model,group,t),p in project.items():
                    if t!='old':
                        continue
                    old = (y@p).real
                    young = (y@project[model,group,'young']).real
                    delta = old-young
                    if key=='total' and group=='Farallon':
                        ref, = [r for r in shares if r['model']==model and r['mode']=='cells'
                                and r['group']==group and r['band']=='deep']
                        np.testing.assert_allclose(delta,float(ref[field]),atol=1.e-8)
                    plates.append(dict(field=field,part=key,model=model,group=group,old=old,
                                       young=young,delta=delta))
    save(OUT/'components.csv',plates)
    save(OUT/'boxes.csv',blocks)
    save(OUT/'filters.csv',filters)


if __name__=='__main__':
    main('--partial' not in sys.argv)
