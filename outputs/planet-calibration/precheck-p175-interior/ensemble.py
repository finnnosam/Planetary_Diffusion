"""Fork the early and late prescribed histories on common material and change only future knots."""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import numpy as np

from pathway import ROOT, OUT, REF, restored, rotations, prescribe, drive, monitor, FIELDS, plate_checkpoint
import earth_trace
from planet_grid.fields import spectrum_field, equirect_nodes
from planet_tectonics.mantle import measured_power_air_m2, placed_share
from planet_reviews.atlas_terrain import reduce_grid
from frozen import masks

CASES = ('actual','held','draw1','draw2','draw3','draw4')
LATE = OUT/'repaired50.npz'
VERSION = 'p175-late-v1'


def sample(m, window, member):
    pw = measured_power_air_m2()
    pw *= 1-placed_share(len(pw)-1)
    rng = np.random.default_rng([175,window,member])
    return [spectrum_field(m.g.xyz,pw,rng) if t > -window else v
            for t,v in zip(m.knots_t,m.unplaced,strict=True)]


def late_expected():
    return {int(-r['t']):r for r in map(json.loads,(earth_trace.OUT/'final.jsonl').read_text().splitlines())}


def match(s, row):
    for k,v in monitor(s,s.state()).items():
        if row[k]!=v:
            raise ValueError((s.t, k, v, row[k]))


def prepare():
    expected = late_expected()
    s,hosts = earth_trace.resume(85)
    for t in range(84,49,-1):
        hosts,_ = drive(s,hosts,ROOT/'stages',t+1)
        match(s,expected[t])
        if t%5==0:
            print('late start',t,flush=True)
    s.host_keys = {k:v.id for k,v in hosts.items()}
    plate_checkpoint._write(s,LATE,VERSION)


def start(window):
    if window==250:
        s,meta = restored(ROOT/'warm',None,True)
        return s,dict(zip(meta['initial_ids'],s.plates,strict=True)),rotations(meta['initial_ids'])
    s,_ = restored(ROOT,None,True)
    plate_checkpoint._read(LATE,s.g.n,s.seed,s.p['threads'],VERSION,s)
    byid = {p.id:p for p in s.plates}
    hosts = {k:byid[i] for k,i in s.host_keys.items() if i in byid}
    del s.host_keys
    return s,hosts,None


def branch(task):
    window,kind = task
    s,hosts,short = start(window)
    m,g = s.mantle,s.g
    assert s.t == -window and s.t in m.knots_t and s.t-m.t0>=m.p['dt_knot_myr']
    before = m.air(s.t)
    if kind == 'held':
        fixed = m._knots_at(m.unplaced,s.t)
        m.air = lambda t: m.flow.h_air+fixed
    elif kind.startswith('draw'):
        m.unplaced = sample(m,window,int(kind[4:]))
    np.testing.assert_array_equal(before,m.air(s.t))
    expected = late_expected() if window==50 else {
        int(-r['t']):r for r in map(json.loads,(REF/'history.jsonl').read_text().splitlines())}
    idx = equirect_nodes(g,720)
    x,y,z = g.xyz.T
    lon,lat = np.degrees(np.arctan2(y,x)),np.degrees(np.arcsin(z))
    box = (lat>-30)&(lat<-20)&(lon>120)&(lon<145)
    folder = OUT/f'w{window}-{kind}'
    folder.mkdir()
    with (folder/'log.jsonl').open('x') as log:
        for age in range(window,209 if window==250 else -1,-1):
            if age<window:
                if age>=240:
                    qs = prescribe(s,short[249-age])
                    s.step()
                    np.testing.assert_allclose([p.Q for p in s.plates],qs,atol=1e-8,rtol=0)
                else:
                    hosts,_ = drive(s,hosts,ROOT/'stages',age+1)
            if age==window or kind=='actual':
                match(s,expected[age])
            st = s.state()
            r = m.flow.record
            np.testing.assert_allclose(r.total_mass()+r.exited_kg,r.deposited_kg,rtol=1e-10)
            row = monitor(s,st)
            if age%10==0:
                z = st['elevation_m']
                far = masks(s)['interior']
                for name,mask in [('far',far),('box',box)]:
                    def avg(a):
                        return float(np.average(a[mask],weights=g.area[mask]))
                    row[name] = dict(wet=100*avg(z<=0), deep=100*avg(z < -500), mean=avg(z),
                                     continent=100*avg(st['continental']))
                grid = reduce_grid(z[idx],4)
                extra = {k:st[k] for k in FIELDS} if age==window else {}
                np.savez_compressed(folder/f'{age}.npz', grid=grid, **extra)
                print(window,kind,age,round(row['far']['wet'],1),flush=True)
            print(json.dumps(row,allow_nan=False),file=log,flush=True)


if __name__=='__main__':
    if 'prepare' in sys.argv:
        prepare()
    else:
        with ProcessPoolExecutor(3) as pool:
            for window in (250,50):
                if window==50 and not LATE.exists():
                    prepare()
                tasks = [(window,k) for k in CASES if not (OUT/f'w{window}-{k}').exists()]
                list(pool.map(branch,tasks))
