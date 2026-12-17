"""Locate the split and count available destinations around the first reader."""
import numpy as np
from audit236 import BASE, OUT, ROOT, CELL
from birth235 import CubeSphere, nearest_nodes, rotate, save


def main():
    g = CubeSphere(217)
    rows = []
    with np.load(OUT/'edge-231.npz') as f:
        child = f['dst'][(f['edge']==CELL).sum(1)==8].item()
    with np.load(BASE/'228.npz') as f:
        moved = f['moves'][1,f['moves'][0]==CELL].item()
    assert moved//g.size==7
    for t in range(231,220,-1):
        with np.load(BASE/f'{t:03}.npz') as f, np.load(BASE/f'{t-1:03}.npz') as nxt:
            pair = np.array([CELL if t>=229 else moved,child])
            assert np.isin(pair,f['live'].cumsum()).all()
            assert child not in nxt['moves'][0] and child not in nxt['removed']
            p = rotate(g,f,pair)[0]
            w = nearest_nodes(g,p)
            j = nearest_nodes(g,p[1:]@f['Q'][np.searchsorted(f['ids'],7)])[0]
            cand = 7*g.size+np.r_[j,g.nbr[j]]
            with np.load(ROOT/f'stages/{t:03}.npz') as stage:
                raw = stage['owner']
            before = np.isin(cand,f['live'].cumsum())
            after = np.isin(cand,nxt['entered'].cumsum())
            arrivals = nxt['moves'][0,np.isin(nxt['moves'][1],cand[~before])]
            rows.append(dict(age=t,parent=pair[0],child=child,km=np.arccos(p[0]@p[1])*g.radius/1.e3,
                             parent_stage=raw[w[0]],child_stage=raw[w[1]],
                             targets_926=(raw[nearest_nodes(g,rotate(g,f,cand)[0])]==926).sum(),
                             occupied=before.sum(),after=after.sum(),arrivals=' '.join(map(str,arrivals))))
    save(OUT/'branch.csv',rows)


if __name__=='__main__':
    main()
