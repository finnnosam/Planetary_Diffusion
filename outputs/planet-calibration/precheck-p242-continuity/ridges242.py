"""Check mapped ridge openings independently of the transform selection."""
import numpy as np
import sys
from control242 import OUT, ROOT, save
from compare240 import CubeSphere, nearest_nodes
from planet_grid.fields import rotation
from scripts.earth_contacts import lines, closest


def check(g,t,name):
    with np.load(OUT/'control'/f'g{t}.npz') as old, np.load(OUT/name/f'g{t}.npz') as new:
        cells = np.flatnonzero(old['new_crust'])
        still = new['new_crust']
    with np.load(ROOT/f'stages/{t+1:03}.npz') as stage:
        lab = stage['owner']
        lab[np.isin(lab,stage['missing'])] = -1
        rotations = {}
        for key,omega in zip(stage['ids'],stage['omega'],strict=True):
            a = np.linalg.norm(omega)
            rotations[key] = rotation(omega/a,a) if a else np.eye(3)
    h = np.sqrt(g.area.mean())/g.radius
    markers = np.zeros(len(cells),bool)
    xyz = g.xyz[cells]
    for kind,_,(a,b),line,_ in lines(t+1,h/2):
        if kind!='gpml:MidOceanRidge' or a not in rotations or b not in rotations:
            continue
        u,v = xyz@rotations[a],xyz@rotations[b]
        apart = (lab[nearest_nodes(g,u)]==b)&(lab[nearest_nodes(g,v)]==a)
        i = np.flatnonzero(apart)
        if i.size:
            # Both swept images straddle the ridge. Check the opening centre.
            mid = u[i]+v[i]
            mid /= np.linalg.norm(mid,axis=1)[:,None]
            markers[i] |= closest(mid,line)[1]<=h
    w = cells[markers]
    changed = w[~still[w]]
    if name=='combined':
        with np.load(OUT/'long'/f'g{t}.npz') as f:
            print(t,'trench alone shares',(~f['new_crust'][changed]).sum(),'of',len(changed))
    return dict(run=name,t=t,ridge=len(w),remaining=still[w].sum(),area=g.area[w].sum()/1e6,
                still_km2=g.area[w[still[w]]].sum()/1e6)


if __name__=='__main__':
    g = CubeSphere(217)
    results = [check(g,t,name) for name,ages in [('carry',range(232,227,-1)),('north3',range(65,59,-1)),
                                                 ('combined',range(31,25,-1))] for t in ages]
    for name in sys.argv[1:]:
        results.extend(check(g,r['t'],name) for r in results[:17])
    save(OUT/'ridges.csv',results)
    for name in ('carry','north3','combined',*sys.argv[1:]):
        print(name,*[sum(r[k] for r in results if r['run']==name)
                     for k in ('ridge','remaining','area','still_km2')])
