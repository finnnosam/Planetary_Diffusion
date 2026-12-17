"""Compare the age of the original material with mapped seafloor at the same coordinates."""
import json
import numpy as np
import h5py
from planet_grid.paths import DATA
from birth235 import sources, OUT, OLD, save
from compare234 import ledger, trench
from match234 import nearest


def sample(time,lon,lat):
    files = {int(f.stem.split('-')[-1]):f for f in (DATA/'Muller2019').rglob('*AgeGrid-*.nc')}
    result = np.full(len(time),np.nan)
    for t in np.unique(time):
        use = time==t
        with h5py.File(files[int(t)]) as f:
            x,y = f['lon'][:],f['lat'][:]
            j = np.rint((lon[use]-x[0])/(x[1]-x[0])).astype(int)
            i = np.rint((lat[use]-y[0])/(y[1]-y[0])).astype(int)
            z = f['z'][:][i,j]
            result[use] = np.where((z>=0)&(z<=500),z,np.nan)
    return result


def main():
    d = sources()
    with np.load(OUT/'provenance.npz') as f:
        origin,steps,tracks = f['origins'],f['steps'],f['tracks']
    a,t,addr,w,b,lon,lat = origin.T
    i = a.astype(int)
    err = np.bincount(i,w*b)+d['born']
    good = abs(err)<.001
    assert good[d['pulse']].sum()>=1436
    raw = ledger()
    cells = {k:v[raw['mid']] for k,v in raw.items()}
    for field in ('down','site','mass','when'):
        np.testing.assert_array_equal(cells[field],d[field])
    ref = nearest(cells,trench(),False)
    wt = w*d['area'][i]
    initial = t==250
    rows = []
    # Split each parcel into source components. Age is linear in the stored read weights.
    # Do not attribute non-linear thermal mass to the individual contributors.
    start = np.bincount(i,w*initial)
    np.testing.assert_allclose(np.bincount(i,w),1.)
    inherited = start>.999
    fresh = start<.001
    hole = np.bincount(steps[:,0].astype(int),steps[:,2]*steps[:,5],minlength=len(good))>0
    copied = np.bincount(steps[:,0].astype(int),steps[:,2]*(1-steps[:,5]),minlength=len(good))>0
    groups = {'pulse':d['pulse'],'middle':d['mid'],'Izanagi pulse':d['pulse']&(d['donor']==926)}
    for group,take in groups.items():
        base = take[i]&good[i]
        area = wt[base].sum()
        for label,j in [('all',base),('initial',base&initial),('new',base&~initial),
                        ('direct ridge',base&~initial&~copied[i]&~hole[i]),
                        ('hole',base&hole[i]),('overlap',base&copied[i])]:
            if not j.any():
                continue
            def avg(v):
                return np.average(v[j],weights=wt[j])
            age = b-d['burial'][i]
            expected = ref['age_ref'][i]
            rows.append(dict(group=group,kind=label,coverage=area/d['area'][take].sum(),share=wt[j].sum()/area,
                             age=avg(age),ref=avg(expected),bias=avg(age-expected),
                             contribution=avg(age-expected)*wt[j].sum()/area,
                             components=j.sum(),addresses=len(set(zip(t[j],addr[j])))))
    save(OUT/'birth.csv',rows)
    # Same-coordinate samples are distinct from a comparison with the closest trench at burial.
    # Sample every 5 Myr plus all activation dates. Missing cells are not zero-age floor.
    u,site,key,weight,x,y = tracks.T
    q = site.astype(int)
    along = np.load(OUT/'along.npy')
    ocean = sample(np.r_[u,t],np.r_[x,lon],np.r_[y,lat])
    init_ocean = ocean[len(u):]
    tm = ocean[:len(u)]
    rows = []
    def report(tag,group,time,keep,actual,reference,area):
        use = keep&np.isfinite(reference)
        if not keep.any():
            return
        def mean(v):
            return np.average(v[use],weights=area[use]) if use.any() else None
        rows.append(dict(tag=tag,group=group,age=time,area_km2=area[keep].sum()/1e6,
                         coverage=area[use].sum()/area[keep].sum(),sim=mean(actual),ref=mean(reference),
                         bias=mean(actual-reference)))
    for tag,sel in groups.items():
        for label,m in [('initial',initial),('new',~initial)]:
            report(tag+' creation',label,0,sel[i]&good[i]&m,b-t,init_ocean,wt)
        for label,m in [('initial',inherited),('new',fresh)]:
            chosen = (sel&good&m)[q]
            for age in np.unique(u[chosen]):
                report(tag,label,age,chosen&(u==age),along,tm,weight*d['area'][q])
    save(OUT/'grids.csv',rows)
    # Spatial concentration and sample coverage for the large old tail.
    with (OLD/'replay-250.jsonl').open() as f:
        hosts = {r['age']:r['ids'] for r in map(json.loads,f)}
    from planet_grid.sphere_graph import CubeSphere
    n = CubeSphere(217).size
    rows = []
    for age in sorted(hosts,reverse=True):
        j = (u==age)&(good&d['pulse']&(d['age']>170))[q]
        if not j.any():
            continue
        grids = (key[j]//n).astype(int)
        area = weight[j]*d['area'][q[j]]
        for grid in np.unique(grids):
            take = grids==grid
            rows.append(dict(age=age,grid=grid,motion=hosts[age].get(str(grid),-1),
                             area_share=area[take].sum()/area.sum(),ref_coverage=np.average(
                                 np.isfinite(tm[j][take]),weights=area[take])))
    save(OUT/'old-grids.csv',rows)
    np.savez_compressed(OUT/'audit.npz',error=err,initial=start,age_ref=ref['age_ref'],hole=hole,
                        copied=copied,age_at_source=init_ocean,along=tm)


if __name__=='__main__':
    main()
