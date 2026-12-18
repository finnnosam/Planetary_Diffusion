"""Distinguish missing reconstructed floor ages from a missing nearby trench."""
import numpy as np
from run249 import OUT, PAIRS, NAMES, data, nearest, select, save
from match244 import E3


def main(repaired=False):
    with np.load(E3/'trenches.npz') as f:
        ref = dict(pos=f['xyz'],burial=f['t'],donor=f['sub_pid'],host=f['over_pid'])
        convergent = f['conv_mm_yr']>0
        area = f['length_km']*f['conv_mm_yr']
    with np.load(E3/'ages.npz') as f:
        dated = np.isfinite(f['age_myr'])
    if repaired:
        with np.load(OUT/'supplement.npz') as f:
            for k,key in zip(('pos','burial','donor','host'),('xyz','t','sub_pid','over_pid')):
                ref[k] = np.concatenate((ref[k],f[key]))
            convergent = np.r_[convergent,f['conv_mm_yr']>0]
            dated = np.r_[dated,np.isfinite(f['age'])]
            area = np.r_[area,f['length_km']*f['conv_mm_yr']]
    rows = []
    remote = []
    for name in ('local','continuity'):
        d = data(name)
        for pair,label in zip(PAIRS,NAMES):
            a = select(d,pair)&(d['burial']>=50)&(d['burial']<100)
            u = {k:v[a] for k,v in d.items()}
            same = convergent&select(ref,pair)
            age = same&dated
            raw = same&(ref['burial']>=50)&(ref['burial']<100)
            for clock in ('entry','front'):
                t = u['burial']+(np.isin(u['source'],[1,5]) if clock=='front' else 0)
                _,km = nearest(u,ref,t,age)
                _,km2 = nearest(u,ref,t,same)
                idx,km3 = nearest(u,ref,t,convergent)
                def mass(mask):
                    return u['mass'][mask].sum()/1.e19
                if clock=='entry':
                    lon = np.degrees(np.arctan2(u['pos'][:,1],u['pos'][:,0]))
                    lat = np.degrees(np.arcsin(u['pos'][:,2]))
                    for lo in range(50,100,5):
                        j = (km3>150)&(t>=lo)&(t<lo+5)
                        if not j.any():
                            continue
                        def mean(a):
                            return np.average(a[j],weights=u['mass'][j])
                        remote.append(dict(source=name,pair=label,lo=lo,kg19=mass(j),
                                           km=mean(km3),lon=mean(lon),lat=mean(lat),
                                           same=mass(j&same[idx]),speed=mean(u['speed'])*1000))
                rows.append(dict(source=name,pair=label,clock=clock,area_km2=u['area'].sum()/1.e6,
                                 raw_km2=area[raw].sum(),dated_km2=area[raw&dated].sum(),
                                 inside=mass(km<=150),missing_age=mass((km>150)&(km2<=150)),
                                 different=mass((km2>150)&(km3<=150)),far=mass(km3>150)))
    save(OUT/('revised.csv' if repaired else 'coverage.csv'),rows)
    if not repaired:
        save(OUT/'remote.csv',remote)


if __name__=='__main__':
    main()
    main(True)
