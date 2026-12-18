"""Blind backtracking check on older seafloor maps, retaining only previously undated inputs."""
import numpy as np
from run251 import OUT, PAIRS, select, save
from path250 import reconstruction, spin
from supply251 import archive
from recover249 import DATA
from sample_ages import sample, read_grid
from compare234 import annotate, P, mf, coords
from match244 import nearest


def trial():
    d = archive()
    use = select(d,PAIRS[0])&(d['burial']>=100)&(d['burial']<125)&(d['speed']>0)
    d = {k:v[use] for k,v in d.items()}
    model,_ = reconstruction()
    angle = np.deg2rad([.5,1.,1.5])[:,None,None]
    p = np.cos(angle)*d['pos']-np.sin(angle)*d['direction']
    t = d['burial'].astype(int)
    ages = np.full((6,len(t)),np.nan)
    for stage in range(100,130):
        xyz = read_grid(next(DATA.rglob(f'*AgeGrid-{stage}.nc')))
        for lag in range(6):
            j = np.flatnonzero(t==stage-lag)
            if not len(j):
                continue
            q = p[:,j]
            if lag:
                rot = model.get_rotation(float(stage),int(PAIRS[0][0]),float(stage-lag),
                                         use_identity_for_missing_plate_ids=False)
                if rot is None:
                    continue
                axis,a = rot.get_euler_pole_and_angle()
                q = spin(q,np.array(axis.to_xyz()),a)
            lon,lat = [v.reshape(3,-1) for v in coords(q.reshape(-1,3))]
            values = sample(lon,lat,*xyz)
            valid = np.isfinite(values)
            ages[lag,j] = values[np.argmax(valid,axis=0),np.arange(len(j))]+lag
    np.testing.assert_allclose(ages[0],d['age'],atol=1.e-5,rtol=0,equal_nan=True)
    valid = np.isfinite(ages[1:])
    lag = np.argmax(valid,axis=0)+1
    estimate = ages[lag,np.arange(len(t))]
    area = d['area']
    known = np.isfinite(d['age'])
    _,km = nearest(d,d,t,~known)
    tests = []
    for label,j in [('held',known),('edge',known&(km<=150)),('missing',~known)]:
        k = j&np.isfinite(estimate)
        def mean(x):
            return np.average(x[k],weights=area[k])
        error = estimate-d['age']
        tests.append(dict(group=label,n=j.sum(),valid=k.sum(),area=area[j].sum(),recovered=area[k].sum(),
                          lag=mean(lag),age=mean(estimate),bias=mean(error) if label!='missing' else None,
                          mae=mean(abs(error)) if label!='missing' else None))
    save(OUT/'ages.csv',tests)
    for row in tests:
        print(row)
    for row in tests[:2]:
        assert row['mae']<10 and abs(row['bias'])<5
    j = (~known)&np.isfinite(estimate)
    a = area[j]*1.e6
    mass = a*mf.thermal_mass_excess(estimate[j],P['rho_mantle'],P['rho_water'])
    more = annotate(dict(burial=t[j],age=estimate[j],mass=mass,speed=d['speed'][j]/1000,
                         pos=d['pos'][j],direction=d['direction'][j],area=a,
                         donor=d['donor'][j],host=d['host'][j]))
    more['confirmation'] = more['burial']
    np.savez(OUT/'earlier.npz',**more)


if __name__=='__main__':
    trial()
