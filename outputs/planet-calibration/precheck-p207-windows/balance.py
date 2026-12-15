"""Sum solid changes at distinct sites and estimate floors' minimum fill volumes."""
import csv
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.isostasy import _solid_thickness,bulk_thickness
from planet_tectonics.params import PARAMS
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT
from scripts.earth_event_atlas import save


def integrate():
    source=OUT/'ledger-250'
    with (source/'budget.csv').open() as f:
        rows=list(csv.DictReader(f))
    columns=('assigned','collision','erosion','other','extra_h','assigned_sed','deposit','removed','extra_s')
    nms=list(dict.fromkeys(v['region'] for v in rows))
    summed=[]
    dates=(250,210,200,199,150,146,141,140,130,114,90,51,30,20,10,0)
    for name in nms:
        groups=[v for v in rows if v['region']==name and v['sample']=='fixed']
        if not groups:
            continue
        assert len(groups)==250
        for t,u in [(250,0),(200,0),(145,141),(130,110),(51,0),(30,0),*zip(dates,dates[1:])]:
            g=groups[250-t:250-u]
            x,y=g[0],g[-1]
            assert (int(x['age']),int(y['age']))==(t-1,u)
            m={k:sum(float(v[k]) for v in g) for k in columns}
            a={'km3_'+k:sum(float(v['km3_'+k]) for v in g) for k in (*columns,'delta','delta_sed')}
            np.testing.assert_allclose(float(y['crust'])-float(x['initial']),sum(m[k] for k in columns[:5]),atol=1.e-5)
            np.testing.assert_allclose(float(y['solid'])-float(x['initial_sed']),sum(m[k] for k in columns[5:]),atol=1.e-5)
            summed.append(dict(region=name,start=t,end=u,modern=float(x['area']),before=float(x['before']),
                               after=float(y['after']),T0=float(x['initial']),T1=float(y['crust']),
                               S0=float(x['initial_sed']),S1=float(y['solid']),**m,**a))
    save(source/'integral.csv',summed)


def fill():
    p=PARAMS
    assert p['sediment_compaction']
    reg=Regions(CubeSphere(217))
    rows=[]
    for f in sorted((OUT/'floor-control-250').glob('floor-*.npz')):
        t=int(f.stem.split('-')[1])
        with np.load(f) as d:
            z,s,b,c=(d[k].astype('f8') for k in ('z','solid','bulk','cont'))
        phi,c0=[np.where(c,p[x],p[y]) for x,y in [('phi0_continent','phi0_ocean'),
                  ('compaction_c_continent_per_km','compaction_c_ocean_per_km')]]
        h=bulk_thickness(s,phi,c0)
        np.testing.assert_allclose(h,b,atol=2.e-3)
        depth=np.maximum(-z,0.)
        # A detached new layer requires less solid than burying and
        # compacting the original one. Both calculations omit flexure.
        loose=_solid_thickness(depth,phi,c0)
        burial=_solid_thickness(h+depth,phi,c0)-s
        np.testing.assert_array_less(loose,burial+1.e-5)
        for name,m in reg.masks.items():
            for label,mask in [('all',m),('fixed',m&(reg.paths['key'][250]>=0)),
                               ('partial',m&(reg.paths['key'][250]<0))]:
                use=mask&(reg.paths['key'][t]>=0)
                if not use.any():
                    continue
                a=reg.a[use]
                def vol(x):
                    return a@x[use]*1000.
                rows.append(dict(region=name,age=t,sample=label,area=a.sum(),wet=a@(z[use]<=0),
                                 deficit=vol(depth),loose=vol(loose),burial=vol(burial),
                                 cover=vol(s),wet_cover=vol(s*(z<=0))))
    save(OUT/'ledger-250'/'fill.csv',rows)


if __name__=='__main__':
    integrate()
    fill()
