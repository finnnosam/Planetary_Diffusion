"""Trace both 40 Ma forks into the same pre-branch donor history."""
import csv

import numpy as np
from locations import CACHE, END, OUT, load, sample, grid, distance, save
from branch import START
from links import Links, MIX, SEAM, read_blocks
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_paths import find, previous


def trace(mode,xyz,g):
    pos,keys = [],[]
    reason = np.full(len(xyz),'complete',dtype='U20')
    stop = np.full(len(xyz),-1)
    for age in range(END+1):
        path = OUT/mode if age<=START else CACHE
        with np.load(path/f'{age:03}.npz') as f:
            if not age:
                key = f['reader'][nearest_nodes(g,xyz)]
            live = find(f['live'].cumsum(),key)[1]
            bad = ~live & (stop<0)
            reason[bad] = 'no live column'
            stop[bad] = age
            key[~live] = -1
            slot = np.searchsorted(f['ids'],key//g.size)
            x = np.einsum('ijk,ik->ij',f['Q'][slot],g.xyz[key%g.size])
            x[~live] = np.nan
            pos.append(x)
            keys.append(key.copy())
            if age==END:
                break
        path = OUT/mode if age<START else CACHE
        with np.load(path/f'{age:03}.npz') as f:
            if age<START:
                blocks = [Links(*(f[f'{i}_{k}'] for k in ('dst','src','flags'))) for i in range(int(f['count']))]
                removed = f['removed']
            else:
                blocks,removed = read_blocks(g,age,f)
            entered = find(f['entered'].cumsum(),key)[1]
            reused = np.isin(key,removed)
            ok = entered & ~reused
            old = previous(key,f['moves'])
            flags = np.zeros(len(key),'u1')
            for b in reversed(blocks):
                b.reverse(old,flags)
            for mask,label in [(~entered,'no input column'),(reused,'removed address'),
                               (flags&MIX!=0,'mixed donor'),(flags&SEAM!=0,'seam copy')]:
                bad = (stop<0) & mask
                reason[bad] = label
                stop[bad] = age+1
            key = np.where(ok & (flags&(MIX|SEAM)==0),old,-1)
    return np.array(keys),np.array(pos),stop,reason


def compare(arm):
    cells,xyz,tr,topo,use = sample()
    g = CubeSphere(217)
    w = grid(180).area[cells]/1e6
    for mode in ['control',arm]:
        key,pos,stop,reason = trace(mode,xyz,g)
        np.savez_compressed(OUT/(mode+'-paths.npz'),key=key,pos=pos,stop=stop,reason=reason)
        if mode=='control':
            np.testing.assert_array_equal(key,tr['key'][:END+1])
            np.testing.assert_allclose(pos,tr['pos'][:END+1],atol=1.e-12)
        with (OUT/(mode+'.csv')).open() as f:
            daily = list(csv.DictReader(f))
        assert len(daily)==START
        def field(k):
            return np.array([float(d[k]) for d in daily])
        print(mode,'net error,transfer,boundary,max peak',np.average(field('velocity_error'),weights=field('net_mkm2')),
              field('transfer_mkm2').mean(),field('boundary_km').mean(),field('peak').max())
    before = distance(tr['pos'][:END+1],topo['xyz'][:END+1])
    after = distance(pos,topo['xyz'][:END+1])
    far = np.isfinite(before[END]) & (before[END]>250)
    rows = []
    for age in range(END+1):
        b,a = before[age],after[age]
        for region,sel in [('all',np.ones_like(far)),('original outliers',far),('original other',~far)]:
            valid = sel & np.isfinite(a+b)
            def mean(v):
                return np.average(v[valid],weights=w[valid])
            row = dict(age=age,group=region,common=valid.sum(),area=w[valid].sum(),
                       lost=np.sum(sel&np.isfinite(b)&~np.isfinite(a)),
                       gained=np.sum(sel&~np.isfinite(b)&np.isfinite(a)),
                       lost_mkm2=w[sel&np.isfinite(b)&~np.isfinite(a)].sum(),
                       gained_mkm2=w[sel&~np.isfinite(b)&np.isfinite(a)].sum(),
                       control=mean(b),trial=mean(a),control_far=np.sum(valid&(b>250)),
                       trial_far=np.sum(valid&(a>250)),control_far_area=w[valid&(b>250)].sum(),
                       trial_far_area=w[valid&(a>250)].sum(),
                       improved=np.sum(valid&(a<b-1)),worse=np.sum(valid&(a>b+1)))
            rows.append(row)
            if age in [40,150]:
                print(row)
    save(OUT/(arm+'-summary.csv'),rows)
    print('8802',before[[25,26,40,150],8801],after[[25,26,40,150],8801])


if __name__=='__main__':
    import sys
    assert sys.argv[1] in ('guard','persist')
    compare(sys.argv[1])
