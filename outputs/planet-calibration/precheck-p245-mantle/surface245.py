"""Paired coupled test using the historical diagnostics and moving PALEOMAP sites."""
from unittest.mock import patch
import numpy as np
from flow245 import OUT, PATHS, save, rms, fields, PARTIAL, compare_depth
from earth244 import records, CubeSphere, present, balance
from audit240 import table, positive, removed
from flux241 import ledger, trench, decorate, stats
import earth241


def main():
    g = CubeSphere(217)
    checks,surface,ground,gravity,track,flux = [],[],[],[],[],[]
    e = trench()
    for name in ('control','coupled'):
        path = OUT/name
        log = records(path,[42])
        assert len(log)==42 and all(r['contact_rule']=='local' for r in log.values())
        if name=='control':
            ref = records(PATHS['local'],[250])
            assert all(r['digest']==ref[t]['digest'] and r['supply']==ref[t]['supply'] for t,r in log.items())
        check = balance(path,[log[t] for t in range(41,-1,-1)])
        counts = 0
        for t in log:
            with np.load(path/f'loss-{t:03}.npz') as f:
                a,b = removed(f),positive(f)
                assert all(f['removed_match'][a[k]] for k in b)
                counts += len(b)
        present(g,name,path,log[0],ground,gravity,surface)
        with np.load(path/'loads.npz') as f,np.load(path/'surface-0.npz') as v:
            n,h,s,_ = fields(PARTIAL,f['loads'])
            np.testing.assert_allclose(h.sum(0),v['H'],atol=1.e-8)
            gravity[-1]['cap_corr'] = compare_depth(s)[0]['cap_corr']
        checks.append(dict(**check,paid=counts,first_peak=log[41]['peak'],first_sea=log[41]['sea'],sea=log[0]['sea']))
        d = decorate(ledger(path,42,0),e)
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
    changes = []
    for t in [41,*range(40,-1,-5)]:
        with np.load(OUT/'control'/f'surface-{t}.npz') as a,np.load(OUT/'coupled'/f'surface-{t}.npz') as b:
            sea = log[t]['sea']-ref[t]['sea']
            dh = b['raw']-a['raw']+sea
            changes.append(dict(t=t,sea=sea,ground_rms=np.sqrt(np.average(dh**2,weights=g.area)),
                                flow_rms=rms(b['H']-a['H'],1,31),peak_change=np.max(abs(dh))))
    for file,rows in [('inventory',checks),('gravity',gravity),('surface',surface),('ground',ground),
                      ('lowlands',track),('flux',flux),('steps',changes)]:
        save(OUT/f'paired-{file}.csv',rows)


if __name__=='__main__':
    main()
