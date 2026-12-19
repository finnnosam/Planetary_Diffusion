"""Compare histories without changing the simulator's surface scaling or water."""
from run261 import OUT,np,save,mf,R,RADII,PROFILES
from profiles247 import score,observed,MODELS,kernels
from budget232 import fields,prod,rms
from compare257 import columns
from states259 import read
from audit259 import DATA
from planet_tectonics.slab_transport import Interior,YEAR


def band(z,x):
    return x[(z>=1700)&(z<2500)].sum(0)


def main():
    z = (R-RADII)/1e3
    d = mf.alm_l(31)
    w = np.where(mf.alm_m(31)>0,2.,1.)*(d<=24)
    obs = {}
    for model in MODELS:
        depth,fast,slow = observed(model)
        obs[model] = band(depth,fast+slow)
        print(model,columns(depth,fast+slow))
    with np.load(DATA/'historical_geoid/geoid.npz') as f:
        np.testing.assert_array_equal(f['age_ma'],np.arange(0,251,5))
        curve = {int(age):mf.spectrum(n,31)[2]**.5 for age,n in zip(f['age_ma'],f['geoid'])}
    rows,dated,comparison = [],[],[]
    cache = {}
    for law in ('open','partial'):
        for path in sorted(OUT.glob('*-*-*-*.npz')):
            code,mode,transport,sub = path.stem.split('-')
            if mode!=law and transport!='kinematic':
                continue
            profile = next((p for p in PROFILES if code.endswith(p)),'sh08')
            k = kernels(profile,tuple(RADII))[int(law=='partial')]
            if (law,profile) not in cache:
                cache[law,profile] = Interior(k)
            op = cache[law,profile]
            meta = dict(source=code,law=law,transport=transport,sub=int(sub))
            log = read(path.with_suffix('.csv'))
            with np.load(path) as f:
                series = f['x']
            for i,x in enumerate(series):
                age = i*5
                n,h,s,_ = fields(k,x)
                col = band(z,x)
                p = op.coefficients(x)[:,0]
                work = -mf.G*(p*x.conj()).real@w*RADII**2/YEAR/1e12
                m = x[:,0].real*np.sqrt(4*np.pi)*RADII**2
                deep = z>700.
                speed = work[deep].sum()*1.e12*YEAR*1000/(m[deep].sum()*mf.G) if m[deep].sum() else 0.
                stats = dict(age=age,MF0=curve[age],degree2=mf.spectrum(n,31)[2]**.5,
                             body=work.sum(),deep_work=work[deep].sum(),descent=speed)
                dated.append(dict(**meta,**stats))
                if age:
                    continue
                match = {}
                for name,f in obs.items():
                    match[name] = prod(col,f)/rms(col)/rms(f)
                    match[name+'_diff'] = rms(col-f)/1.e6
                with np.errstate(invalid='ignore'):
                    out = score((n,h.sum(0),s))
                    if profile!='sh08':
                        alt = kernels('sh08',tuple(RADII))[int(law=='partial')]
                        a,b,c,_ = fields(alt,x)
                        comparison.append(dict(**meta,**score((a,b.sum(0),c))))
                rows.append(dict(**meta,**stats,**out,**columns(z,x),**match,retained=log[-1]['mass'],
                                 returned=log[-1]['returned'],loss=log[-1]['exit']))
    save(OUT/'scores.csv',rows)
    save(OUT/'dated.csv',dated)
    if comparison:
        save(OUT/'common.csv',comparison)


if __name__=='__main__':
    main()
