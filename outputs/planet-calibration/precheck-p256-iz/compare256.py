"""Regional shape, amplitude and geoid response under matched observation operators."""
import numpy as np
from run256 import OUT,CODES,MODES,SPLIT,save,read,score,image,center,B
from region255 import LON,MODELS,observed,distance
from profiles247 import kernels,R,prod,OBS
from flow245 import RADII
from compare248 import references,metrics
from compare247 import band

PROFILES = ('sh08','H84','R93','LR98')
CASES = [f'{k}-sh08' for k in ('00','01','10','11')]+['11-'+p for p in PROFILES[1:]]


def shape(u):
    lon,lat,col = center(u)
    w = np.cos(B)
    m = u.clip(min=0).sum(0)
    def mean(mask):
        return (w[mask]*m[mask]).sum()/w[mask].sum()
    return dict(lon=lon,lat=lat,column=col,west=mean(LON<145),east=mean(LON>=145))


def main():
    rows,cohorts,refs,gravity = [],[],{},[]
    for model in MODELS:
        z,a,b = observed(model)
        refs[model] = image(z,a+b)
    save(OUT/'observed.csv',[dict(name=m,**shape(u)) for m,u in refs.items()])
    proxy = list(references())
    for code in CODES:
        for mode in (*MODES,*SPLIT,*CASES):
            p = OUT/f'{code}-{mode}'
            meta = dict(code=code,mode=mode)
            with np.load(p/'final.npz') as f:
                full,label,y,z = [f[k] for k in ('full','label','y','z')]
                if mode in CASES:
                    supply = f['supply']
                    for name,v,w in zip(('old','recent'),f['masses'],supply):
                        cohorts.append(dict(**meta,age=name,depth=v@z/v.sum(),supply=w,
                                            z1700=v[z>=1700].sum()/w,z2100=v[z>=2100].sum()/w))
                    total = supply.sum()
                    mass = f['masses'].sum(0)
                else:
                    total = float(read(p/'checks.csv')[-1]['admitted'])
                    mass = f['profile']
            log = read(p/'checks.csv')
            assert len(log)==250
            err = max(float(v['error']) for v in log)
            assert err<1.e-10
            net = image(z,full[:-8])
            part = image(z,label[:-8])
            support = (net>0)*np.cos(B)
            share = (support*part).sum()/(support*net).sum()
            row = dict(**meta,**shape(net),share=share,**score(y),error=err,
                       depth=mass@z/mass.sum(),z1700=mass[z>=1700].sum()/total,
                       z2100=mass[z>=2100].sum()/total,z2500=mass[z>=2500].sum()/total)
            for model,u in refs.items():
                row[model+'_km'] = distance(center(net),center(u))
                row[model+'_rmse'] = np.sqrt(np.average((net.clip(min=0).sum(0)-u.clip(min=0).sum(0))**2,
                                                       weights=np.cos(B)))
            # Use the shared sh08 response for the seismic comparison.
            r = tuple(np.r_[R-1000*z,RADII[:8]])
            kernel = kernels('sh08',r)[1]
            sig = band(kernel,full,1700,2500)
            for model,kind,b in proxy:
                row[model+'_'+kind] = metrics(sig,b)['corr']
            rows.append(row)
            if mode in CASES:
                profile = mode.split('-')[1]
                k = kernels(profile,r)[1]
                np.testing.assert_allclose(y[0],k.geoid(full),atol=1.e-7)
                for name,x in [('full',full),('removed',full-label),('young',label)]:
                    a = k.geoid(x)
                    gravity.append(dict(**meta,field=name,**{m:1-prod(a-b,a-b)/prod(b,b) for m,b in OBS.items()}))
    for key,table in [('results',rows),('cohorts',cohorts),('gravity',gravity)]:
        save(OUT/(key+'.csv'),table)


if __name__=='__main__':
    main()
