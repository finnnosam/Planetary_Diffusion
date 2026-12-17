"""Identify which rigid stages actually reach the moving sample and preserve both losses."""
import csv
import numpy as np
from planet_grid.fields import nearest_nodes, rotation
from replay237 import ROOT,OUT
from compare237 import read,CubeSphere,save


def main():
    g = CubeSphere(217)
    rows,losses = [],[]
    for rule in ('copy','virtual','advected'):
        folder = OUT/f'{rule}-250'
        steps = {r['age']:r for r in read(folder/'replay-250.jsonl')}
        assert [m[0] for m in steps[228]['moved']]==[95274,95275]
        for old,grid,idx in steps[228]['moved']:
            taken = []
            for t in range(228,217,-1):
                with np.load(folder/f'loss-{t:03}.npz') as f:
                    j = (f['down']==grid)&(f['site']==idx)&np.isclose(-f['born'],steps[229]['birth'][old-95274])
                    if j.any():
                        taken.append(dict(rule=rule,donor=old,grid=grid,site=idx,entry=-f['entry'][j].item(),
                                          confirmation=t,km2=f['area'][j].item()/1e6,mass=f['mass'][j].item()))
            assert len(taken)==1
            losses.extend(taken)
        if rule=='virtual':
            continue
        with (OUT/f'{rule}-verify.csv').open() as f:
            for r in csv.DictReader(f):
                t,w = int(r['age']),int(r['world'])
                with np.load(ROOT/f'stages/{t+1:03}.npz') as stage:
                    v = stage['omega']
                    xyz = np.array([g.xyz[w]@rotation(o/a,a) if a else g.xyz[w]
                                    for o,a in zip(v,np.linalg.norm(v,axis=1))])
                    src = nearest_nodes(g,xyz)
                    owner = stage['owner'][src]
                    # This check is for the two rigid labels at the example.
                    # Unassigned network points do not certify a rigid hit.
                    pair = np.isin(stage['ids'],[380,926])
                    assert (owner[pair]>=0).all() and not np.isin(owner[pair],stage['missing']).any()
                    hits = stage['ids'][owner==stage['ids']]
                rows.append(dict(rule=rule,**r,rigid=' '.join(map(str,hits)),stored=steps[t]['alive'][2]))
    save(OUT/'branch.csv',rows)
    save(OUT/'parents.csv',losses)


if __name__=='__main__':
    main()
