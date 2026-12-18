"""How much of the apparent older Farallon difference reflects missing ages?"""
import numpy as np
from run251 import OUT, save, load, select, PAIRS
from windows251 import WINDOWS
from path250 import BEFORE
from match244 import E3, nearest


def archive():
    with np.load(E3/'trenches.npz') as f, np.load(BEFORE/'supplement.npz') as a:
        k = {key:np.concatenate((f[key],a[key])) for key in
             ('t','sub_pid','over_pid','xyz','conv_mm_yr','length_km','n_over')}
        with np.load(E3/'ages.npz') as g:
            ages = np.r_[g['age_myr'],a['age']]
    return dict(pos=k['xyz'],burial=k['t'],donor=k['sub_pid'],host=k['over_pid'],
                speed=k['conv_mm_yr'],area=k['conv_mm_yr']*k['length_km'],
                direction=k['n_over'],age=ages)


def main():
    ref = archive()
    active = ref['speed']>0
    same = active&select(ref,PAIRS[0])
    dated = same&np.isfinite(ref['age'])
    local = load('local')
    take = select(local,PAIRS[0])&(local['burial']>=100)
    d = {k:v[take] for k,v in local.items()}
    e = load('repaired')
    rows = []
    categories = []
    for clock in ('entry','front'):
        t = d['burial']+(np.isin(d['source'],[1,5]) if clock=='front' else 0)
        idx,dist = nearest(d,ref,t,dated)
        _,raw = nearest(d,ref,t,same)
        _,any_pair = nearest(d,ref,t,active)
        for lo,hi in (*WINDOWS,(100,250)):
            period = (ref['burial']>=lo)&(ref['burial']<hi)
            j = (d['burial']>=lo)&(d['burial']<hi)
            m = j&(dist<=150)
            q = (e['burial']>=lo)&(e['burial']<hi)&select(e,PAIRS[0])
            def avg(v):
                return np.average(v,weights=d['area'][m]) if m.any() else None
            def area(sel):
                return d['area'][sel].sum()/1.e12
            def kg(sel):
                return d['mass'][sel].sum()/1.e19
            np.testing.assert_allclose(e['area'][q].sum()/1.e6,ref['area'][period&dated].sum())
            rows.append(dict(clock=clock,lo=lo,hi=hi,local=area(j),raw=ref['area'][period&same].sum()/1.e6,
                             dated=ref['area'][period&dated].sum()/1.e6,local_kg=kg(j),
                             ref_kg=e['mass'][q].sum()/1.e19,matched=area(m),matched_kg=kg(m),
                             age=avg(d['age'][m]),ref_age=avg(ref['age'][idx[m]]),
                             speed=avg(d['speed'][m]*1000),ref_speed=avg(ref['speed'][idx[m]]),km=avg(dist[m])))
            for key,sel in [('mapped',m),('gap',j&(dist>150)&(raw<=150)),
                            ('different',j&(raw>150)&(any_pair<=150)),('remote',j&(any_pair>150))]:
                if not sel.any():
                    continue
                w = d['mass'][sel]
                p = np.average(d['pos'][sel],axis=0,weights=w)
                categories.append(dict(clock=clock,lo=lo,hi=hi,group=key,area=area(sel),kg=kg(sel),
                                       lon=np.degrees(np.arctan2(p[1],p[0])),
                                       lat=np.degrees(np.arcsin(p[2]/np.linalg.norm(p)))))
    save(OUT/'supply.csv',rows)
    save(OUT/'locations.csv',categories)


if __name__=='__main__':
    main()
