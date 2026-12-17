"""Factorial response, fixed tracks, measured water level and mantle diagnostics."""
import numpy as np
from unittest.mock import patch
from trace241 import BASE, FULL, OUT, LAST, ROOT, prior, forced, read, save, CubeSphere
from flux241 import records, decorate, trench, ledger, stats
from compare240 import present, nearest_nodes, SITES, masks
from audit240 import positive, branch, table, CASES


def guards(g):
    rows,details = branch(g,'incoming-unique',42)
    good = {r['site']:float(r['represented']) for r in table(CASES,'results')
            if r['same']=='1' and float(r['represented'])>0}
    assert len(good)==478 and len(details)==664 and all(r['identical_loss'] for r in details)
    assert not any(r['old_copies'] for r in rows)
    found = {r['original_site']:r['km2'] for r in details if r['group']=='common' and r['after']}
    assert found.keys()==good.keys()
    np.testing.assert_allclose(list(found.values()),[good[k] for k in found])
    print('Archived groups verified')


def collateral(path):
    # Exact event signatures only, not an assertion of shared ancestry.
    lost = gained = changed = 0
    for t in range(41,-1,-1):
        with np.load(FULL/f'loss-{t:03}.npz') as x,np.load(path/f'loss-{t:03}.npz') as y:
            a,b = positive(x),positive(y)
            lost += len(a.keys()-b.keys())
            gained += len(b.keys()-a.keys())
            common = list(a.keys()&b.keys())
            i,j = [[r[k] for k in common] for r in (a,b)]
            changed += np.logical_or.reduce([x[k][i]!=y[k][j] for k in
                                             ('cell','over','source','entry','area','mass')]).sum()
    return dict(lost=lost,gained=gained,changed=changed)


def main():
    g,e = CubeSphere(217),trench()
    guards(g)
    with np.load(BASE.parent/'lagged-tracks.npz') as f, np.load(SITES/'sites.npz') as a:
        tr,sites = dict(f),dict(a)
    np.testing.assert_array_equal(tr['site'],sites['site'])
    valid = (tr['key'][:43]>=0).all(0)
    nodes = {t:nearest_nodes(g,tr['pos'][t,valid]) for t in (0,42)}
    with patch.object(forced,'_restore_driver',prior.initializer):
        s,_ = forced.resume(ROOT,42,FULL)
    initial = s._surface[1][nodes[42]]+s.sea_level
    sea0 = s.sea_level
    del s
    effects,checks,ground,gravity,surface,tracks,series = [],[],[],[],[],[],[]
    for arm in ('full','A','B','AB','restart'):
        path = FULL if arm=='full' else LAST/'incoming-42' if arm=='restart' else OUT/arm
        start = 250 if arm=='full' else 42
        log = records(path,[start])
        rows = [log[t] for t in range(41,-1,-1)]
        d = decorate(ledger(path,start,0),e)
        for region in ('East Asia','global','Andes','other'):
            j = (d['burial']>=8)&(d['burial']<=32)&d[region]
            row = dict(arm=arm,region=region,**stats(d,j))
            row['aligned'] = row['mass']-row['opposed']
            effects.append(row)
            print(arm,region,*[round(row[k]/unit,3) for k,unit in
                  zip(('area','opposed','aligned','pct'),(1e6,1e18,1e18,1))])
            if region in ('East Asia','global'):
                for t in range(32,7,-1):
                    series.append(dict(arm=arm,region=region,t=t,**stats(d,j&(d['burial']==t))))
        water = max(abs(r['water']-1335e6) for r in rows)
        err = max(abs(r['supplied']-r['remaining']-r['exited'])/r['supplied'] for r in rows)
        assert water<.001 and err<1.e-11
        present(g,arm,path,rows[-1],ground,gravity,surface)
        checks.append(dict(arm=arm,water=water,error=err,peak=max(r['peak'] for r in rows),
                           rms=rows[-1]['rms'],vr=gravity[-1]['chambat_VR'],sea=rows[-1]['sea'],
                           **collateral(path)))
        with np.load(path/'surface-0.npz') as f:
            end = f['raw'][nodes[0]]+log[0]['sea']
        begin = tr['ground'][42,valid] if arm=='restart' else initial
        sea = tr['sea'][42] if arm=='restart' else sea0
        for name,m in list(masks(sites).items())[:5]:
            j = m[valid]
            def mean(x):
                return np.average(x[j],weights=sites['area'][m&valid])
            tracks.append(dict(arm=arm,region=name,n=j.sum(),total=m.sum(),start=mean(begin),end=mean(end),
                               ground=mean(end-begin),sea=log[0]['sea']-sea))
    for name,rows in [('effects',effects),('checks',checks),('present',ground),('gravity',gravity),
                      ('surface',surface),('tracks',tracks),('series',series)]:
        save(OUT/f'{name}.csv',rows)


if __name__=='__main__':
    main()
