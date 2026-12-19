"""Match simulated material and independently resolved trench flux on two clocks."""
import json
import numpy as np
from trace234 import mf, BASE, OUT, PRIOR, save
from pair234 import E3

P = json.loads((BASE/'params.json').read_text())
DIP = np.deg2rad(P['slab_dip_deg'])
R = 6371e3


def coords(p):
    return np.degrees(np.arctan2(p[:,1],p[:,0])),np.degrees(np.arcsin(p[:,2]))


def box(p):
    lon,lat = coords(p)
    return (lon>=120)&(lon<150)&(lat>=30)&(lat<60)


def annotate(d):
    p,v = d['pos'],d['direction']
    a = 660e3/np.tan(DIP)/R
    d['cross'] = np.cos(a)*p+np.sin(a)*v
    d['when'] = d['burial']-660/(d['speed']*1e3*np.sin(DIP))
    d['in_box'] = box(d['cross'])
    d['depth'] = 660+12*d['when']
    d['mid'] = d['in_box']&(d['depth']>=1000)&(d['depth']<1700)
    d['pulse'] = d['in_box']&(d['when']>=75)&(d['when']<80)
    d['factor'] = mf.thermo_ratio(25+50*np.floor(d['depth']/50))
    np.testing.assert_allclose(d['mass'],d['area']*mf.thermal_mass_excess(
        d['age'],P['rho_mantle'],P['rho_water']),rtol=1.e-10)
    return d


def trench_geometry():
    """All converging segments, including those with no measured floor age."""
    with np.load(E3/'trenches.npz') as f:
        T = dict(f)
    with np.load(E3/'ages.npz') as f:
        age = f['age_myr']
    j = T['conv_mm_yr']>0
    area = T['length_km'][j]*T['conv_mm_yr'][j]*1.e6
    return dict(burial=T['t'][j],age=age[j],speed=T['conv_mm_yr'][j]/1000,
                pos=T['xyz'][j],direction=T['n_over'][j],area=area,
                donor=T['sub_pid'][j],host=T['over_pid'][j])


def trench():
    """Thermal input is restricted to the age-supported part of the geometry."""
    raw = trench_geometry()
    j = np.isfinite(raw['age'])
    d = {k:v[j] for k,v in raw.items()}
    d['mass'] = d['area']*mf.thermal_mass_excess(d['age'],P['rho_mantle'],P['rho_water'])
    return annotate(d)


def matched_pair(d,rows,row):
    # Old loss archives only know the plates at removal. Keep that
    # interpretation for legacy observations, including old pending entries.
    pair = [np.array([row['ids'].get(str(i),-1) for i in d[k]]) for k in ('down','over')]
    if 'front_time' not in d:
        return pair
    time = -d['front_time']
    for k,v in zip(('front_down','front_over'),pair):
        plate = d[k]
        for t in np.unique(time[np.isfinite(time)]):
            # The first front of a short replay may predate the archive.
            ids = rows[t]['ids'] if t in rows else {}
            j = (time==t)&(plate>=0)
            v[j] = [ids.get(str(i),-1) for i in plate[j]]
    return pair


def ledger(folder=OUT,first=250,last=25,*,prior_rows=None):
    rows = {}
    starts = (first,) if first!=250 and (folder/f'replay-{first}.jsonl').exists() else (250,100,85)
    for start in starts:
        path = folder/f'replay-{start}.jsonl'
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            row = json.loads(line)
            if row['age']!=start or start not in rows:
                rows[row['age']] = row
    fronts = rows if prior_rows is None else {**prior_rows,**rows}
    items = []
    for a in range(first-1,last-1,-1):
        row = rows[a]
        if not row['supply']['supplied_kg']:
            continue
        with np.load(folder/f'loss-{a:03}.npz') as f:
            d = {k:f[k] for k in f.files if not k.startswith('removed_')}
        np.testing.assert_allclose(d['mass'].sum(),row['supply']['supplied_kg'],rtol=1.e-12)
        donor,host = matched_pair(d,fronts,row)
        d.update(donor=donor,host=host,burial=-d['entry'],
                 age=d['entry']-d['born'],confirmation=np.full(len(d['mass']),a))
        items.append(d)
    if any('front_time' in d for d in items):
        for d in items:
            if 'front_time' not in d:
                d.update(front_time=np.full(len(d['entry']),np.nan),
                         front_down=np.full_like(d['down'],-1),front_over=np.full_like(d['over'],-1))
    return annotate({k:np.concatenate([d[k] for d in items]) for k in items[0]})


def stats(d,take):
    m = d['mass'][take]
    area = d['area'][take]
    def mean(v,w=m):
        return np.average(v,weights=w) if w.sum() else None
    return dict(n=len(m),km2=area.sum()/1e6,kg=m.sum(),at_depth_kg=(m*d['factor'][take]).sum(),
                kg_m2=m.sum()/area.sum() if area.sum() else None,
                floor_myr=mean(d['age'][take],area),burial=mean(d['burial'][take]),
                speed_mm_yr=mean(d['speed'][take]*1000),crossing=mean(d['when'][take]),
                lag=mean((d['burial']-d['confirmation'])[take]) if 'confirmation' in d else None,
                reversed=m[(d['donor'][take]==301)&(d['host'][take]==926)].sum(),
                izanagi=m[d['donor'][take]==926].sum())


def subsets(d):
    entered = (d['burial']<=84)&(d['burial']>=76)
    return {'middle':d['mid'],'pulse':d['pulse'],'late pulse':entered&d['pulse'],
            'late supply':entered&d['in_box'],'late trench':entered&box(d['pos']),
            'late pair':entered&np.isin(d['donor'],[301,926])&np.isin(d['host'],[301,926])&
                        (d['donor']!=d['host'])}


def summarize(cases):
    summary,pairs,annual = [],[],[]
    for name,d in cases.items():
        for tag,take in subsets(d).items():
            if (name=='pair' and not tag.startswith('late')) or (name in ('early','retain') and tag=='middle'):
                continue
            summary.append(dict(run=name,group=tag,**stats(d,take)))
            for u,v in np.unique(np.stack([d['donor'][take],d['host'][take]],1),axis=0):
                j = take&(d['donor']==u)&(d['host']==v)
                pairs.append(dict(run=name,group=tag,sub=u,over=v,**stats(d,j)))
        for t in range(110,25,-1):
            for tag,j in [('entry',d['in_box']&(d['burial']==t)),
                          ('crossing',d['in_box']&(np.floor(d['when'])==t))]:
                if j.any():
                    annual.append(dict(run=name,clock=tag,age=t,**stats(d,j)))
    save(OUT/'summary.csv',summary)
    save(OUT/'pairs.csv',pairs)
    save(OUT/'annual.csv',annual)


def confirm(d):
    flow = np.load(PRIOR/'control/crossings.npz')['flow']
    t,m,b,s = flow[:,:4].T
    # First advance after confirmation can catch up to an older physical crossing.
    step = np.minimum(np.floor(d['when']),d['confirmation']-1)
    j = (step<85)&(step>=28)
    ix = np.flatnonzero(j)[np.argsort(-step[j],kind='stable')]
    # All in-scope entries have been confirmed by 25 Ma.
    expected = flow[:len(ix)]
    got = np.column_stack([d['when'][ix],d['mass'][ix],-d['burial'][ix],
                           d['speed'][ix]*np.sin(DIP),d['cross'][ix]])
    np.testing.assert_allclose(got,expected,atol=1.e-9,rtol=1.e-12)
    assert flow[len(ix),0]<28
    target = box(flow[:,4:])&(t>=75)&(t<80)
    assert target.sum()==d['pulse'].sum()==1460
    np.testing.assert_allclose(m[target].sum(),d['mass'][d['pulse']].sum())
    print('Verified',len(ix),'crossings')


if __name__=='__main__':
    d = ledger()
    confirm(d)
    summarize(dict(control=d,E3=trench(),pair=ledger(OUT/'pair',85,70),
                   early=ledger(OUT/'early',100,70),retain=ledger(OUT/'retain',100,70)))
