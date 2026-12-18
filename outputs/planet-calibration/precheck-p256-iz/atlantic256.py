"""Compare traced Farallon concentration with the sign of the Atlantic seismic column."""
import numpy as np
from run256 import OUT,CODES,save
from global256 import synth,region,prod,OBS,kernels,R,RADII


def check(code):
    dest = OUT/f'{code}-atlantic'
    with np.load(dest/'final.npz') as f:
        z,x,tags = f['z'],f['full'],f['tags']
    deep = (z>=1700)&(z<2500)
    mass = np.load(dest/'pair.npy')
    n = mass.shape[1]
    lon = np.arange(n*2)*180/n
    lat = 90-(np.arange(n)+.5)*180/n
    tile = ((lat[:,None]>=0)&(lat[:,None]<30)&(lon>=300))
    with np.load(OUT/f'{code}-control'/'origin.npz') as a:
        back = a['ans'][(a['donor']==902)&(a['host']==101),1].sum()
    np.testing.assert_allclose(mass[deep][:,tile].sum(),back,rtol=1.e-10)
    np.testing.assert_allclose(tags.sum(0)[:-8],x[:-8],atol=1.e-8,rtol=1.e-10)
    k = kernels('sh08',tuple(np.r_[R-z*1000,RADII[:8]]))[1]
    cell,w = region(180)
    area = w*(cell==23)
    # Anomaly operator removes a uniform layer. Redistribute only the
    # specified tracer inside this depth range, leaving other depths intact.
    for label,part in [('control',0.),('pair',tags[0]),('all_farallon',tags[0]+tags[1])]:
        b = x.copy()
        b[:-8][deep] = (x-part)[:-8][deep]
        g = k.geoid(b)
        v = b[:-8][deep]
        v[:,0] = 0.
        column = (area*synth(v.sum(0),180)).sum()/area.sum()
        yield dict(code=code,dispersed=label,column=column,
                   **{key:1-prod(g-o,g-o)/prod(o,o) for key,o in OBS.items()})


if __name__=='__main__':
    save(OUT/'atlantic.csv',[r for code in CODES for r in check(code)])
