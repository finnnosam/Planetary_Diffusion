"""Use the original E3 sampling convention for the newly resolved segments."""
import numpy as np
from recover249 import DATA, OUT
from sample_ages import read_grid, sample
from run249 import data, save
from match244 import E3
from compare234 import P, mf, coords, annotate


def points(t):
    a = np.deg2rad([.5,1.,1.5])[:,None,None]
    p = np.cos(a)*t['xyz']-np.sin(a)*t['n_over']
    return [v.reshape(3,-1) for v in coords(p.reshape(-1,3))]


def main():
    chunks = []
    for lo in range(0,251,25):
        with np.load(OUT/f'extra-{lo}.npz') as f:
            chunks.append(dict(f))
    t = {k:np.concatenate([a[k] for a in chunks]) for k in chunks[0]}
    with np.load(E3/'trenches.npz') as f:
        baseline = f['stats']
        np.testing.assert_allclose(t['stats'][:,:2],baseline[:,:2])
        # Allow 1 cm across the global sum of arcs from two pygplates builds.
        assert np.all(t['stats'][:,2]+baseline[:,2]<=baseline[:,1]+1.e-5)
        assert np.all(t['stats'][:,3]<=baseline[:,3])
        changed = np.unique(t['t']).astype(int)
        if not np.all(t['stats'][changed,3]<baseline[changed,3]):
            raise ValueError('Expected the original strict E3 archive, not an already repaired table')
        with np.load(E3/'points.npz') as p:
            x,y = points({k:f[k][:2000] for k in ('xyz','n_over')})
            np.testing.assert_allclose((x-p['lon'][:,:2000]+180)%360-180,0.,atol=1.e-6)
            np.testing.assert_allclose(y,p['lat'][:,:2000],atol=1.e-6)
    lon,lat = points(t)
    age = np.full(len(t['t']),np.nan)
    for tt in np.unique(t['t']):
        path = next(DATA.rglob(f'*AgeGrid-{int(tt)}.nc'))
        x,y,z = read_grid(path)
        for a,b in zip(lon,lat):
            take = (t['t']==tt)&~np.isfinite(age)
            age[take] = sample(a[take],b[take],x,y,z)
    raw = t['conv_mm_yr']>0
    j = raw&np.isfinite(age)
    area = t['length_km']*t['conv_mm_yr']*1.e6
    mass = area[j]*mf.thermal_mass_excess(age[j],P['rho_mantle'],P['rho_water'])
    more = annotate(dict(burial=t['t'][j],age=age[j],mass=mass,speed=t['conv_mm_yr'][j]/1000,
                         pos=t['xyz'][j],direction=t['n_over'][j],area=area[j],
                         donor=t['sub_pid'][j],host=t['over_pid'][j]))
    original = data('earth')
    np.savez(OUT/'repaired.npz',**{k:np.concatenate((v,more[k])) for k,v in original.items()})
    np.savez(OUT/'supplement.npz',**t,age=age)
    rows = []
    for tt in np.unique(t['t']):
        for plate in np.unique(t['sub_pid'][t['t']==tt]):
            i = (t['t']==tt)&(t['sub_pid']==plate)
            rows.append(dict(t=tt,plate=plate,length=t['length_km'][i].sum(),n=i.sum(),
                             raw=area[i&raw].sum()/1.e6,dated=area[i&j].sum()/1.e6,
                             kg=mass[i[j]].sum()))
    save(OUT/'added.csv',rows)
    print(len(age),raw.sum(),j.sum(),area[raw].sum()/1.e6,area[j].sum()/1.e6,mass.sum())


if __name__=='__main__':
    main()
