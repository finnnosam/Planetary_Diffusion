"""Independent sensitivity archive. No change to the measured E3 ages or geometry."""
import numpy as np
from run251 import OUT, save
from path250 import spin, reconstruction, KM
from supply251 import archive
from recover249 import DATA
from sample_ages import read_grid, sample
from compare234 import coords


def estimates(d):
    t = d['burial'].astype(int)
    model,_ = reconstruction()
    donor = d['donor'].astype(int)
    a = np.deg2rad([.5,1.,1.5])[:,None,None]
    positions = np.cos(a)*d['pos']-np.sin(a)*d['direction']
    grids = {int(p.stem.split('-')[-1]):p for p in DATA.rglob('*AgeGrid-*.nc')}
    trial = np.full((6,len(t)),np.nan)
    offsets = np.zeros_like(trial,dtype=np.int8)
    by_date = {age:np.flatnonzero(t==age) for age in range(251)}
    # Degenerate arcs can yield an unstable normal from the endpoint
    # cross product. Preserve zero-lag samples but never extrapolate them.
    live = (donor>0)&(abs((d['pos']*d['direction']).sum(1))<=1.e-10)
    for stage in range(251):
        xyz = read_grid(grids[stage])
        for lag in range(min(5,stage)+1):
            j = by_date[stage-lag]
            if lag:
                j = j[live[j]]
                for k in np.unique(donor[j]):
                    ix = j[donor[j]==k]
                    rot = model.get_rotation(float(stage),int(k),float(stage-1),
                                             use_identity_for_missing_plate_ids=False)
                    if rot is None:
                        live[ix] = False
                        continue
                    pole,angle = rot.get_euler_pole_and_angle()
                    positions[:,ix] = spin(positions[:,ix],np.array(pole.to_xyz()),angle)
                j = j[live[j]]
            if not len(j):
                continue
            lon,lat = [v.reshape(3,-1) for v in coords(positions[:,j].reshape(-1,3))]
            values = sample(lon,lat,*xyz)
            ok = np.isfinite(values)
            off = np.argmax(ok,axis=0)
            trial[lag,j] = values[off,np.arange(len(j))]+lag
            offsets[lag,j] = (off+1)*ok.any(0)
        if stage%50==0:
            print('age grid',stage)
    np.testing.assert_allclose(trial[0],d['age'],atol=1.e-5,rtol=0,equal_nan=True)
    return trial,offsets


def boundary(d):
    pair = d['donor'].astype(np.int64)*100000+d['host'].astype(np.int64)
    key = pair*1000+d['burial'].astype(int)
    edge = np.zeros(len(pair),bool)
    for j in np.split(np.argsort(key),np.cumsum(np.unique(key,return_counts=True)[1])[:-1]):
        missing = ~np.isfinite(d['age'][j])
        if missing.any() and not missing.all():
            xyz = d['pos'][j]
            edge[j[~missing]] = (xyz[~missing]@xyz[missing].T).max(1)>=np.cos(150/KM)
    return edge


def stats(d,ages,offsets):
    edge = boundary(d)
    area = d['area']
    known = np.isfinite(d['age'])
    earliest = np.isfinite(ages[1:]).argmax(0)+1
    ii = np.arange(len(area))
    first = ages[earliest,ii]
    rows = []
    def summarize(label,k,m,est):
        valid = m&np.isfinite(est)
        def avg(x):
            return np.average(x[valid],weights=area[valid]) if valid.any() else None
        err = est-d['age']
        measured = label!='missing'
        rows.append(dict(group=label,test=k,area=area[m].sum(),sampled=area[valid].sum(),n=valid.sum(),
                         mean=avg(est),mae=avg(abs(err)) if measured else None,
                         bias=avg(err) if measured else None,
                         above20=avg(abs(err)>20) if measured else None))
    for group,m in [('held',known),('edge',edge),('missing',~known)]:
        summarize(group,'first',m,first)
        for k,a in enumerate(ages[1:],1):
            summarize(group,f'lag{k}',m,a)
        for start in range(0,250,50):
            summarize(group,f't{start}',m&(d['burial']>=start)&(d['burial']<start+50),first)
        for plate in np.unique(d['donor'].astype(int)):
            summarize(group,f'p{plate}',m&(d['donor']==plate),first)
    save(OUT/'age_checks.csv',rows)
    for row in rows:
        if row['test']=='first':
            print(row)
    j = ~known&np.isfinite(first)
    np.savez(OUT/'inferred.npz',index=d['index'][j],age=first[j],lag=earliest[j],offset=offsets[earliest,ii][j])
    for a in rows:
        if a['group']!='missing' and a['test']=='first':
            assert a['mae']<10 and abs(a['bias'])<5


def main():
    d = archive()
    j = np.flatnonzero(d['speed']>0)
    d = {k:v[j] for k,v in d.items()}
    d['index'] = j
    ages,offsets = estimates(d)
    np.savez(OUT/'backtrack.npz',ages=ages,offsets=offsets)
    stats(d,ages,offsets)


if __name__=='__main__':
    main()
