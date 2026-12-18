"""Compare the actual stresses applied in the live replay with both saved controls."""
from unittest.mock import patch
import numpy as np
from weak246 import OLD, OUT, save, metrics, rms, compare_depth
from surface245 import (CubeSphere, records, balance, present, table, positive, removed, ledger, trench,
                        decorate, stats, earth241, PATHS)
from compare246 import read


def main():
    g = CubeSphere(217)
    path = OUT/'coupled'
    log = records(path,[42])
    control = records(OLD/'control',[42])
    previous = records(OLD/'coupled',[42])
    ref = records(PATHS['local'],[250])
    assert all(r['digest']==ref[t]['digest'] and r['supply']==ref[t]['supply'] for t,r in control.items())
    assert len(log)==len(previous)==len(control)==42 and all(r['contact_rule']=='local' for r in log.values())
    check = balance(path,[log[t] for t in range(41,-1,-1)])
    paid = 0
    for t in log:
        with np.load(path/f'loss-{t:03}.npz') as f:
            a,b = removed(f),positive(f)
            assert all(f['removed_match'][a[k]] for k in b)
            paid += len(b)
    check.update(paid=paid,first_peak=log[41]['peak'],first_sea=log[41]['sea'],sea=log[0]['sea'])
    name = 'mean'
    ground,surface,flux,track,changes = [],[],[],[],[]
    # present() calculates terrain and also a radial gravity estimate. Replace
    # that estimate with the low-degree solution from MantleFlow.update.
    present(g,name,path,log[0],ground,[],surface)
    with np.load(OUT/'applied.npz') as a,np.load(path/'loads.npz') as x,np.load(path/'surface-0.npz') as v:
        np.testing.assert_allclose(x['loads'],a['x'],atol=1.e-9)
        np.testing.assert_array_equal(a['h'],v['H'])
        depth = compare_depth(a['s'])[0]
        gravity = dict(run=name,**metrics(a['n'],a['h']),transition_km=depth['cap_km'],cap_corr=depth['cap_corr'])
    d = decorate(ledger(path,42,0),trench())
    for reg in ('global','East Asia','Andes'):
        j = d[reg]&(d['burial']>=8)&(d['burial']<=32)
        flux.append(dict(run=name,region=reg,**stats(d,j)))
    with patch.multiple(earth241,OUT=path,FULL=path,records=lambda *_:log):
        earth241.lowlands(g)
    series = table(path,'earth-lowlands')
    for old,now in zip([r for r in series if r['t']=='40'],[r for r in series if r['t']=='0'],strict=True):
        assert old['region']==now['region'] and old['mode']==now['mode']
        sea,relative,earth = [float(now[k])-float(old[k]) for k in ('sea','model_m','earth_m')]
        track.append(dict(run=name,region=old['region'],mode=old['mode'],n=old['n'],
                          ground=sea+relative,sea=sea,relative=relative,earth=earth))
    for branch,history in [('control',control),('coupled',previous)]:
        for t in [41,*range(40,-1,-5)]:
            with np.load(OLD/branch/f'surface-{t}.npz') as a,np.load(path/f'surface-{t}.npz') as b:
                sea = log[t]['sea']-history[t]['sea']
                dh = b['raw']-a['raw']+sea
                changes.append(dict(reference=branch,t=t,sea=sea,ground_rms=np.sqrt(np.average(dh**2,weights=g.area)),
                                    flow_rms=rms(b['H']-a['H'],1,31),peak_change=np.max(abs(dh))))
    save(OUT/'paired-steps.csv',changes)
    for file,rows in [('inventory',[check]),('gravity',[gravity]),('surface',surface),('ground',ground),
                      ('lowlands',track),('flux',flux)]:
        prior = read(OLD/f'paired-{file}.csv')
        for r in prior:
            if r['run']=='coupled':
                r['run'] = 'flow'
        for r in rows:
            r['run'] = name
        save(OUT/f'paired-{file}.csv',prior+rows)


if __name__=='__main__':
    main()
