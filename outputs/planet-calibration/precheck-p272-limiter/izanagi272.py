"""Check payment identity, paired geometry, release sensitivity and trajectory errors."""
from base272 import (OUT, PRIOR, SCHEMES, read, save, CODES, np, patch, pulse271,
                     stats, matched271, R, UNIT)
from base269 import inputs, file
from compare234 import coords, DIP
from coverage269 import nearest, trench_geometry, ROOT, CubeSphere, nearest_nodes, offset
import front271


def select(age,donor,p):
    lon,lat = coords(p)
    return (age==81)&(donor==926)&(lon>=120)&(lon<140)&(lat>=35)&(lat<55)


def fronts():
    log = front271.records(front271.PATHS['local'],[250])
    with patch.object(front271,'OUT',OUT):
        d = front271.paid(log,88,74)
    active = select(d['age'],d['down'],d['pos'])
    local = inputs('local')
    old = select(local['burial'],local['donor'],local['pos'])
    for k in ('pos','direction','mass','area','speed'):
        np.testing.assert_array_equal(d[k][active],local[k][old])
    g = trench_geometry()
    grid = CubeSphere(217)
    rows = []
    for t in np.unique(d['obs'][active]):
        idx = np.flatnonzero(active&(d['obs']==t))
        for clock,when in [('front',t),('burial',81)]:
            hit,dist = nearest(d['pos'][idx],g,np.flatnonzero(g['burial']==when))
            dot = (d['direction'][idx]*g['direction'][hit]).sum(1)
            points = offset(g['pos'][hit],g['direction'][hit],1.)
            with np.load(ROOT/f'stages/{when:03}.npz') as f:
                motion = f['owner'][nearest_nodes(grid,points)]
            pairs = np.column_stack([d['front_down'][idx],d['front_over'][idx],g['donor'][hit],
                                     g['host'][hit],np.isfinite(g['age'][hit])])
            assert pairs[:,:2].min()>=0
            for pair in np.unique(pairs,axis=0):
                mask = (pairs==pair).all(1)
                j = idx[mask]
                rows.append(dict(clock=clock,observed=t,down=pair[0],over=pair[1],refDown=pair[2],
                    refOver=pair[3],known=pair[4],n=len(j),km2=d['area'][j].sum()/1.e6,
                    median=np.median(dist[mask]),maxKm=dist[mask].max(),opposed=(dot[mask]<0).sum(),
                    sameMotion=(motion[mask]==pair[1]).sum(),refMotion=(motion[mask]==pair[3]).sum(),
                    owners=' '.join(map(str,np.unique(motion[mask])))))
    save(OUT/'fronts.csv',rows)
    rows = []
    for code in (*CODES,'geometry'):
        a = g if code=='geometry' else inputs(code)
        j = select(a['burial'],a['donor'],a['pos'])
        w = a['area'][j]
        known = np.isfinite(a['age'][j])
        rows.append(dict(code=code,n=len(w),km2=w.sum()/1.e6,unknown=w[~known].sum()/1.e6,
                         speed=np.average(a['speed'][j]*1.e3,weights=w),
                         age=np.average(a['age'][j][known],weights=w[known]),
                         thermal=a['mass'][j].sum()/UNIT if 'mass' in a else ''))
    save(OUT/'source.csv',rows)


def delays(code,far,n):
    rows = []
    times,p,m = pulse271.source(code)
    d = inputs(code)
    j = select(d['burial'],d['donor'],d['pos'])
    np.testing.assert_array_equal(m,d['mass'][j])
    distance = 1600 if far else 660/np.tan(DIP)
    theta = distance*1000/R
    release_pos = np.cos(theta)*d['pos'][j]+np.sin(theta)*d['direction'][j]
    if not far:
        np.testing.assert_allclose(p,release_pos,atol=1.e-12)
    p = release_pos
    assert times.min()>20
    path = OUT/'superbee'/f'{code}-exchange-{n}-52.npz' if n else file(code,'coupled')
    with np.load(path) as f:
        series = f['x']
    for case,release in [('free',times),('until70',np.minimum(70,times)),('extra20',times-20)]:
        s = matched271.Markers(271)
        peak = 660.
        peak_time = release.max()
        for t in range(release.max(),-1,-1):
            if len(s.m):
                k,u = divmod(t+.5,5.)
                x = (1-u/5)*series[int(k)]+u/5*series[int(k)+1]
                s.p,s.z = s.g.advect(x,s.p,s.z,np.ones(len(s.m)))
            add = release==t
            s.p = np.concatenate([s.p,p[add]])
            s.z = np.r_[s.z,np.full(add.sum(),660.e3)]
            s.m = np.r_[s.m,m[add]]
            s.tag = np.ones(len(s.m),bool)
            assert s.z.min()>=matched271.CUT and s.z.max()<pulse271.LIMIT
            mean = np.average(s.z,weights=s.m)/1000
            if mean>peak:
                peak,peak_time = mean,t
        lon,lat = coords(s.p)
        band = (s.z>=1000.e3)&(s.z<2000.e3)
        china = band&(lon>=100)&(lon<120)&(lat>=35)&(lat<55)
        values = stats(s)
        elapsed = np.average(release,weights=m)
        if case=='free' and not far and not n:
            ref = read(OUT/'minmod'/f'{code}-pure.csv')
            expected = next(r for r in ref if r['kind']=='original1' and r['ma']=='0')
            np.testing.assert_allclose(values['depth'],float(expected['depth']))
        rows.append(dict(code=code,case=case,n=n,offset=distance,elapsed=elapsed,peak=peak,peakMa=peak_time,
                         rate=(values['depth']-660)/elapsed,
                         band=s.m[band].sum()/m.sum(),china=s.m[china].sum()/m.sum(),**values))
    return rows


def unit(row):
    a,b = np.radians([float(row[k]) for k in ('lon','lat')])
    return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])


def compare(code):
    def key(r):
        return (int(r['n']),int(r['nz']),int(r['ma']),r['kind'])
    tables = {name:{key(r):r for r in read(OUT/name/f'{code}-pure.csv')} for name in SCHEMES}
    for old in read(PRIOR/f'{code}-pure.csv'):
        assert all(tables['minmod'][key(old)][k]==v for k,v in old.items())
    rows = []
    for scheme,records in tables.items():
        for (n,nz,t,kind),r in records.items():
            if kind!='cells':
                assert r==tables['minmod'][key(r)]
                continue
            s = records[n,nz,t,'snapped']
            angle = np.degrees(np.arccos(np.clip(unit(r)@unit(s),-1.,1.)))
            rows.append(dict(code=code,scheme=scheme,n=n,nz=nz,ma=t,angle=angle,
                       error=float(r['depth'])-float(s['depth']),width=float(r['width']),
                       wall=float(r['wall']),refWall=float(s['wall']),lost=float(r['lost'])))
    return rows


if __name__=='__main__':
    print('dip',np.degrees(DIP),'offset km',660/np.tan(DIP))
    fronts()
    save(OUT/'delays.csv',[r for n in (0,48,56) for far in (False,True) for c in CODES
                           for r in delays(c,far,n)])
    rows = sum([compare(c) for c in CODES],[])
    save(OUT/'errors.csv',rows)
    worst = {}
    for name in SCHEMES:
        pair = [r for r in rows if r['n']==48 and r['ma']==0 and r['scheme']==name]
        if name=='minmod':
            control = pair
        elif all(a['width']<b['width'] and abs(a['error'])<abs(b['error']) for a,b in zip(pair,control)):
            worst[name] = max(abs(r['error']) for r in pair)
    assert min(worst,key=worst.get)=='superbee'
