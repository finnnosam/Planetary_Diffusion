"""Quantify the Australian transfer at fixed historical sites and donor addresses."""
import numpy as np
from scripts.earth_window_read import Regions
from scripts.earth_event_atlas import save,marine_surface,main_water,largest,low
from scripts.earth_window_branch import departure
from scripts.earth_windows import OUT


def read():
    sim,hosts,_ = departure(200)
    g = sim.g
    reg = Regions(g)
    p,a = reg.paths,reg.a
    x = p['modern']
    k = p['key'][200]
    rows = []
    for arm in ['before','control','retain','ocean','both']:
        if arm=='before':
            z,c,sea = sim._surface[1],sim.world['cont'],sim.sea_level
            w = p['world'][200]
        else:
            path = OUT/f'birth-200-{arm}'
            with np.load(path/'map.npz') as f:
                z,c,sea = f['z'].astype(float),f['c'],float(f['sea'])
            w = p['world'][199]
            with np.load(path/'donors.npz') as f:
                hit = np.isin(k,f['eligible'])
                src = f['old']
                order = np.argsort(src)
                slot = order[np.searchsorted(src[order],k).clip(max=len(src)-1)]
                moved = src[slot]==k
                delta = (f['t1']-f['t0'])[slot]
                ds = (f['s1']-f['s0'])[slot]
                frac = (g.area[f['new']%g.size]/g.area[src%g.size]-1)[slot]
        ocean = main_water(z,g)
        u = marine_surface(z,g)[0]
        q = k>=0
        for name in ('Australia','Australia_higher','West','Gulf','Eyre','Murray','Amazon','Parana','Europe'):
            m = reg.masks[name]&q
            def mean(v):
                return np.average(v[w[m]],weights=a[m])
            ok = np.zeros(g.size,bool)
            ok[x[m&low(u[w])]] = True
            row = dict(arm=arm,region=name,area=a[m].sum(),sea=sea,z=mean(z),bed=mean(z)+sea,
                       missing=a[m&~c[w]].sum(),raw=a[m&(z[w]<=0)].sum(),marine=a[m&(u[w]<=0)].sum(),
                       main=a[m&ocean[w]].sum(),low=a[m&low(u[w])].sum(),patch=largest(g,g.area/1e12,ok),
                       eligible=np.nan,moved=np.nan,thick=np.nan,cover=np.nan,area_change=np.nan)
            if arm!='before':
                r = m&moved
                row.update(eligible=a[hit&m].sum(),moved=a[r].sum())
                if r.any():
                    row.update(thick=np.average(delta[r],weights=a[r]),cover=np.average(ds[r],weights=a[r]),
                               area_change=np.average(frac[r],weights=a[r]))
            if name=='Australia':
                print(arm,' '.join(f'{key}={row[key]:.3f}' for key in ('area','z','marine','low','patch','thick')))
            rows.append(row)
    save(OUT/'birth-200.csv',rows)


if __name__=='__main__':
    read()
