"""Out-of-window checks of supply, present geoid, ground and relief."""
import json
import sys
import numpy as np
from unittest.mock import patch
from contact235 import OUT, BASE, replay, save, nearest_nodes
from compare235 import compare, regions, ledger, trench, CubeSphere, grid, terrain, reduce_grid, marine_surface, equirect_nodes
from budget232 import kernels, fields, metrics, compare_depth
from sites229 import OUT as SITES, masks


def baseline():
    with patch.object(replay,'OUT',OUT/'baseline'):
        replay.run(42,0,checkpoint=BASE)


def score():
    rows,geography,heights = [],[],[]
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    earth = grid(180)
    tr = dict(np.load(BASE.parent/'lagged-tracks.npz'))
    points = dict(np.load(SITES/'sites.npz'))
    good = tr['key'][0]>=0
    nodes = nearest_nodes(g,tr['pos'][0,good])
    info = json.loads((OUT/'late/replay-42.jsonl').read_text().splitlines()[-1])
    assert info['age']==0
    for name in ('control','unique'):
        original = name=='control'
        path = replay.PRIOR/'control/000.npz' if original else OUT/'late/loads.npz'
        with np.load(path) as f:
            k = kernels(tuple(f['radii']))[1]
            n,h,s,_ = fields(k,f['loads'])
        stats = compare_depth(s)[0]
        rows.append(dict(run=name,**metrics(n,h.sum(0)),transition_km=stats['cap_km']))
        with np.load(BASE/'000.npz' if original else OUT/'late/surface-0.npz') as f:
            raw = f['z'].astype(float) if original else f['raw']
            sea = float(f['sea']) if original else info['sea']
        z = reduce_grid(raw[idx],4).ravel()
        for mode,v in [('raw',z),('marine',marine_surface(z,earth)[0])]:
            a = terrain(v.reshape(180,360))
            geography.append(dict(run=name,mode=mode,sea=sea,median=a['median_m'],land=a['land_pct']))
        ground = raw[nodes]+sea
        if original:
            np.testing.assert_allclose(ground,tr['ground'][0,good],atol=.002)
        for region,j in masks(points).items():
            heights.append(dict(run=name,region=region,
                                height=np.average(ground[j[good]],weights=points['area'][j&good])))
    save(OUT/'gravity.csv',rows)
    save(OUT/'present.csv',geography)
    save(OUT/'ground.csv',heights)


def flux():
    e = trench()
    rows = list(compare(e,e,'E3',True))
    for name,folder in [('control','baseline'),('unique','late')]:
        d = ledger(OUT/folder,42,0)
        rows.extend(compare(d,e,name,True))
    save(OUT/'late.csv',rows)


if __name__=='__main__':
    if 'baseline' in sys.argv:
        baseline()
    else:
        score()
        flux()
