"""Inventory, contacts and the paired 40–0 Ma surface comparison."""
from unittest.mock import patch
import numpy as np
from earth244 import OUT, PREV, PATHS, CubeSphere, present, balance, save, records, regions
from parcels244 import data, available
from audit240 import table
from flux241 import decorate, stats
import earth241
import compare242


class Paths:
    def __truediv__(self,name):
        # Pass 242 saved the original material diagnostics separately from the full run.
        if name=='control':
            return PREV/'control'
        if name=='junction-full':
            return PATHS['junction']
        return PATHS.get(name,OUT/name)


def main():
    g = CubeSphere(217)
    e = data('earth')
    rows,gravity,surface,ground,tracks,flux = [],[],[],[],[],[]
    names = [name for name,_,_ in available()]
    for name in names:
        folder = PATHS[name]
        log = records(folder,[250])
        assert len(log)==250
        row = balance(folder,[log[t] for t in range(249,-1,-1)])
        rows.append(dict(row,run=name,sea=log[0]['sea']))
        present(g,name,folder,log[0],ground,gravity,surface)
        surface[-1]['run'] = name
        local = OUT/name
        local.mkdir(exist_ok=True)
        with patch.multiple(earth241,OUT=local,FULL=folder,records=lambda *_:log):
            earth241.lowlands(g)
        series = table(local,'earth-lowlands')
        for old,now in zip([r for r in series if r['t']=='40'],[r for r in series if r['t']=='0'],strict=True):
            assert old['region']==now['region'] and old['mode']==now['mode']
            sea,relative,earth = [float(now[k])-float(old[k]) for k in ('sea','model_m','earth_m')]
            tracks.append(dict(run=name,region=old['region'],mode=old['mode'],n=old['n'],
                               ground=sea+relative,sea=sea,relative=relative,earth=earth))
        d = data(name)
        for hi,lo in [(32,8),(65,60),(29,26),(239,0)]:
            take = (d['burial']>=lo)&(d['burial']<=hi)
            v = decorate({k:a[take] for k,a in d.items()},e)
            for region in ('East Asia','Andes','global'):
                j = regions(e['pos'])[region]&(e['burial']>=lo)&(e['burial']<=hi)
                flux.append(dict(run=name,hi=hi,lo=lo,region=region,earth=e['area'][j].sum()/1e6,
                                 **stats(v,v[region])))
    for k,v in [('checks',rows),('gravity',gravity),('surface',surface),('ground',ground),
                ('lowlands',tracks),('flux',flux)]:
        save(OUT/f'{k}.csv',v)
    # Avoid the pass 242 shorthand 'junction', which refers to short restarts.
    extra = ['junction-full' if n=='junction' else n for n in names[2:]]
    with patch.object(compare242,'OUT',Paths()):
        compare242.contacts(g,'geometry','geometry','geometry',extra=extra)


if __name__=='__main__':
    main()
