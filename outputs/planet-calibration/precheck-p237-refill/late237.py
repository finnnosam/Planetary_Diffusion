"""Late checkpoint and original ground sites using the pass 235 reference conventions."""
import csv
import numpy as np
from compare237 import OUT, CONTACT, BASE, read, save, compare, ledger, trench, CubeSphere
from late235 import nearest_nodes, SITES, masks, kernels, fields, metrics, compare_depth


def prior(name):
    with (CONTACT/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def main():
    g = CubeSphere(217)
    with np.load(BASE.parent/'lagged-tracks.npz') as f:
        good = f['key'][0]>=0
        nodes = nearest_nodes(g,f['pos'][0,good])
    with np.load(SITES/'sites.npz') as f:
        sites = dict(f)
    ground,gravity,flux = prior('ground'),prior('gravity'),prior('late')
    e = trench()
    for name in ('advected','advected-unique'):
        path = OUT/(name+'-42')
        r = read(path/'replay-42.jsonl')[-1]
        assert r['age']==0
        flux.extend(compare(ledger(path,42,0),e,name,True))
        with np.load(path/'loads.npz') as f:
            k = kernels(tuple(f['radii']))[1]
            n,h,s,_ = fields(k,f['loads'])
        gravity.append(dict(run=name,**metrics(n,h.sum(0)),transition_km=compare_depth(s)[0]['cap_km']))
        with np.load(path/'surface-0.npz') as f:
            level = f['raw'][nodes]+r['sea']
        for region,j in masks(sites).items():
            ground.append(dict(run=name,region=region,
                               height=np.average(level[j[good]],weights=sites['area'][j&good])))
    for tag,table in [('ground',ground),('gravity',gravity),('late',flux)]:
        save(OUT/f'{tag}.csv',table)


if __name__=='__main__':
    main()
