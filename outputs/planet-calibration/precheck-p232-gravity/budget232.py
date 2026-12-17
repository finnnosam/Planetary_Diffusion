"""Fixed-load decomposition in real-field harmonic power. No changes to the simulator."""
import csv
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import legvander

from replay232 import OUT, OUTPUTS, save
from geoid230 import DATA, mf, earth, measure, OUT as OLD

R = 6371.e3
B = R-mf.Z_660_M
LMAX = 31
L = mf.alm_l(LMAX)
W = np.where(mf.alm_m(LMAX)==0,1.,2.)/(4*np.pi)
ETA = mf.read_viscosity(DATA/'mantle/visc.sh08')
DEPTHS = [('all',0,3000),('upper',300,660),('shallow lower',660,1000),
          ('middle',1000,1700),('deep',1700,3000)]


def prod(x,y,lo=2,hi=8):
    return np.sum(W*((x*y.conj()).real)*((L>=lo)&(L<=hi)))


def rms(x,lo=2,hi=8):
    return np.sqrt(prod(x,x,lo,hi))


def sources():
    with np.load(OUTPUTS/'planet-calibration/precheck-p50-geoid/e3_loads.npz') as d:
        r = d['radii']
        yield 'E3 thermodynamic',r,d['loads_0']*mf.thermo_ratio((R-r)/1000)[:,None]
    _,ls = earth.density_loads('smean2',False,300.)
    yield 'full', R-1000*np.array([z for z,_ in ls]),np.stack([a for _,a in ls])
    for name in ('open','partial'):
        with np.load(OLD/f'{name}-loads.npz') as d:
            yield 'prescribed '+name,r,d['loads']
    with np.load(OUT/'adopted.npz') as d:
        yield 'adopted',d['radii'],d['loads']


def geoids():
    for label in ('chambat.31','nakiboglu'):
        tokens = (DATA/'mantle'/f'egm2008-hc-geoid.{label}.ab').read_text().split()
        yield label.split('.')[0],earth.real_to_alm(np.array(tokens[6:],float).reshape(-1,2),LMAX)


def metrics(n,h):
    d = dict(rms=rms(h,1,31),long_m=rms(h,1,3),deg1_m=rms(h,1,1),short_m=rms(h,9,31),
             geoid_m=rms(n),**measure(h*3300,'ocean'),**measure(h*3300,'continent'))
    for k,o in geoids():
        d[k+'_VR'] = 1-prod(n-o,n-o)/prod(o,o)
        d[k+'_ratio'] = rms(n)/rms(o)
        d[k+'_correlation'] = prod(n,o)/(rms(n)*rms(o))
    return d


def cap_filter(radius):
    x = np.cos(np.deg2rad(radius))
    p = legvander([x],LMAX+1)[0]
    l = np.arange(1,LMAX+1)
    return np.r_[1.,(p[:-2]-p[2:])/((2*l+1)*(1-x))][L]


def sites():
    data = np.loadtxt(DATA/'Wang660/MTZ_TOPO.dat')
    lon,lat = np.deg2rad(data[:,:2].T)
    xyz = np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=1)
    assert len(xyz)==412 and np.isfinite(data[:,4]).all()
    return xyz,data[:,4]


def compare_depth(s):
    xyz,z = sites()
    depth = -s/212.e3
    cap = mf.synthesis(depth*cap_filter(10),LMAX,xyz)
    point = mf.synthesis(depth,LMAX,xyz)
    stats = dict(measured_km=z.std(),cap_km=cap.std(),point_km=point.std(),
                 cap_corr=np.corrcoef(cap,z)[0,1],point_corr=np.corrcoef(point,z)[0,1],
                 jump4_km=cap.std()*5.3/4,jump6_km=cap.std()*5.3/6,
                 depth_rms_km=rms(depth,1,31))
    return stats,cap


@lru_cache(None)
def kernels(radii):
    return tuple(mf.FlowKernels(R,radii,*ETA,LMAX,interface=i) for i in ('open','partial'))


def fields(k,x):
    # Each array is layer by harmonic. A sheet contributes its surface
    # density times the radius ratio to degree l+2, including its area.
    c = k.c
    r = k.r[:,None]
    scale = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*L+1))*(L>0)
    s = np.zeros_like(x) if k.interface_load is None else k.interface_load[L].T*x
    surf = k.KH[L].T*x
    parts = dict(load=x*(r/R)**(L+2)*scale, sheet=s*(B/R)**(L+2)*scale,
                 surface=surf*scale, core=k.KC[L].T*x*(c/R)**(L+2)*scale)
    n = sum(parts.values()).sum(0)
    np.testing.assert_allclose(n,k.geoid(x),rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(surf.sum(0),k.surface(x)[0])
    return n,surf/3300,s.sum(0),parts


def budget(name,r,x,opening,partial):
    n0,h0,_,p0 = opening
    n1,h1,_,p1 = partial
    z = (R-r)/1000
    rows = []
    obs = dict(geoids())
    for section,lo,hi in DEPTHS:
        use = (z>=lo)&(z<hi)
        a,b = h0[use].sum(0),h1[use].sum(0)
        for label,i,j in [('all',2,8)]+[(str(l),l,l) for l in range(2,9)]:
            def g(u,v):
                return prod(u,v,i,j)
            row = dict(source=name,depth=section,degree=label)
            d = np.zeros_like(n0)
            for key in p0:
                u,v = p0[key][use].sum(0),p1[key][use].sum(0)
                row[key+'_open_m'] = rms(u,i,j)
                row[key+'_partial_m'] = rms(v,i,j)
                row[key+'_delta_m'] = rms(v-u,i,j)
                for tag,o in obs.items():
                    row[tag+'_'+key] = g(v-u,2*o-n0-n1)/prod(o,o)
                d += v-u
            row['delta_m'] = rms(d,i,j)
            for tag,o in obs.items():
                row[tag+'_delta'] = g(d,2*o-n0-n1)/prod(o,o)
            # The aggregate relief budget spans 1–31. Aggregate geoid terms use 2–8.
            hlo,hhi = (1,31) if label=='all' else (i,j)
            row.update(h_open_m=rms(a,hlo,hhi),h_partial_m=rms(b,hlo,hhi),
                       power_lost_m2=prod(a-b,h0.sum(0)+h1.sum(0),hlo,hhi))
            rows.append(row)
    for tag,o in obs.items():
        change = (prod(o-n0,o-n0)-prod(o-n1,o-n1))/prod(o,o)
        np.testing.assert_allclose(sum(row[tag+'_delta'] for row in rows
                                       if row['depth']!='all' and row['degree']!='all'),change,atol=1.e-11)
    np.testing.assert_allclose(sum(row['power_lost_m2'] for row in rows
                                   if row['depth']!='all' and row['degree']=='all'),
                               rms(h0.sum(0),1,31)**2-rms(h1.sum(0),1,31)**2)
    return rows


def main():
    with (OLD/'geoid.csv').open() as f:
        prior = {(r['source'],r['interface']):r for r in csv.DictReader(f) if r['model']=='sh08'}
    totals,rows,depths = [],[],[]
    caps = {}
    for name,r,x in sources():
        pair = []
        for label,k in zip(('open','partial'),kernels(tuple(r))):
            n,h,s,parts = result = fields(k,x)
            pair.append(result)
            m = metrics(n,h.sum(0))
            if name!='adopted':
                for key,value in m.items():
                    if key in prior[name,label]:
                        np.testing.assert_allclose(value,float(prior[name,label][key]),atol=1e-8)
            totals.append(dict(source=name,interface=label,**m))
        stats,caps[name] = compare_depth(s)
        depths.append(dict(source=name,**stats))
        rows.extend(budget(name,r,x,*pair))
    save(OUT/'gravity.csv',totals)
    save(OUT/'components.csv',rows)
    save(OUT/'seismic.csv',depths)
    data = np.loadtxt(DATA/'Wang660/MTZ_TOPO.dat')
    save(OUT/'caps.csv',[dict(lon=a[0],lat=a[1],depth=a[4],error=a[5],
                              **{k:v[i]-v.mean() for k,v in caps.items()}) for i,a in enumerate(data)])


if __name__=='__main__':
    main()
