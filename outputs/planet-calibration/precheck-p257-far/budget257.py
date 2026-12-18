"""Record longitudinal contributions and controlled outcomes including the whole cohort."""
import numpy as np
from run257 import dest,CODES,OUT,R,L,base,save,masks,Pair
from hosts257 import corrected
from drift257 import SPLIT,NAMES
from compare257 import tile,columns,score
from run257 import PRIOR


def drift(code,n,by_age):
    with np.load(dest(code,n)/('ages.npz' if by_age else 'drift.npz')) as f:
        w,z,t,p,h = (f[k] for k in ('w','lon0','age','parts','history'))
        err = f['errors'].max()
    for a,b in [(0,251)]+[(i,i+25) for i in range(0,250,25)]:
        m = (t>=a)&(t<b)
        if not m.any():
            continue
        avg = np.average(p[m],axis=0,weights=w[m])
        hist = np.average(h[:,m],axis=1,weights=w[m])
        np.testing.assert_allclose(hist[0],avg.sum(0),atol=1.e-10)
        for depth,v in zip(['all','300','1000','1700','2500'],[avg.sum(0),*avg],strict=True):
            names = SPLIT if by_age else NAMES
            row = dict(code=code,n=n,lo=a,hi=b,layer=depth,mass=w[m].sum(),err=err,
                       **dict(zip(names,v,strict=True)))
            row['east'] = v.sum() if by_age else v[:5].sum()
            if by_age:
                for j,name in enumerate(SPLIT[:5]):
                    row['net_'+name] = v[j]+v[j+5]
            yield row


def center(v,g):
    lon = np.arange(2*g.n)*g.delta
    theta = (np.arange(g.n)+.5)*g.delta
    s = (v*np.sin(theta[:,None])).sum(0)
    return np.degrees(np.arctan2(s@np.sin(lon),s@np.cos(lon)))


def effects(code):
    g = base.Thermal(48,1,L)
    z = (R-g.r[:-8])/1000
    deep = (z>=1700)&(z<2500)
    box = tile(g)
    with np.load(PRIOR/f'{code}-control/final.npz') as f:
        upper = f['full'][-8:]
    with np.load(dest(code,48)/'source.npz') as f:
        baseline = masks(f)[0]
        mass = f['mass']
        x = f['cross']
    hosts = ('rotate_host','matched','matched_older') if code=='local' else ()
    if hosts:
        # Very slow old arrivals can still be in transit at 0 Ma.
        e,_ = corrected(Pair(code,48,1,L),False)
        revised = g.incoming(e,0,31)[-8:]
    for key in ('full','older','peak','both','later','sides','701','0','25','50','75','125','150','175','200','225','ancient',*hosts):
        with np.load(OUT/f'{code}-tie{key}/thermal.npz') as f:
            stack = f['normal']
            cross = f['cross']
            use = f['peak_mask'] if key in hosts else baseline
            w = mass[use]
        if key!='701' and key not in hosts:
            np.testing.assert_array_equal(cross,x)
        xyz = np.average(cross[use],axis=0,weights=w)
        lon = np.degrees(np.arctan2(xyz[1],xyz[0]))
        full = g.thermal(stack.sum(0),31)
        full[-8:] = revised if key in hosts else upper
        a = stack[0]*g.volume
        layer = a[deep].sum(0)
        total = layer.sum()
        atl = layer[box==23].sum()
        yield dict(code=code,off=key,entry=lon,lon=center(a.sum(0),g),deep_lon=center(layer,g),
                   mass=w.sum(),depth=z@a.sum((1,2))/a.sum(),deep=total/w.sum(),share=atl/total,
                   atl_kg=atl,western=layer[(box==22)|(box==28)].sum(),**columns(z,full[:-8]),
                   **score(base.endpoint(g,full,'partial')))


if __name__=='__main__':
    for flag,key in enumerate(['drift','ages']):
        save(OUT/(key+'.csv'),[r for code in CODES for n in (48,64) for r in drift(code,n,flag)])
    save(OUT/'effects.csv',[r for code in CODES for r in effects(code)])
