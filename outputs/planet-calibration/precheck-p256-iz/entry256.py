"""Factorial marker placement, with common random draws on the solved flux."""
import sys
from itertools import product
import numpy as np
from paths256 import OUT,base,faces,markers,follow,locate
from run256 import save


def run(code,mode):
    dest = OUT/f'{code}-{mode}'
    with np.load(dest/'entry.npz') as f:
        src = dict(f)
    g = base.Thermal(48,2 if mode=='radial' else 1,24)
    ex = base.Exchange(g)
    idx,frac,start,initial = markers(g,src,mode)
    m = len(src['mass'])
    j = src['donor']==926
    w = src['mass'][j]
    # Three bits in order, 1 means distributed over the receiving cell
    # or time interval. Only iterate over elements admitted by the event.
    modes = list(product((0,1),repeat=3))
    ids = np.tile(idx[:m][j],(len(modes),1))
    pos,times = [],[]
    for radial,angular,time in modes:
        pos.append(np.column_stack((frac[m*radial:m*(radial+1)][j,0],
                                    frac[m*angular:m*(angular+1)][j,1:])))
        times.append(start[m*time:m*(time+1)][j])
    frac = np.vstack(pos)
    start = np.concatenate(times)
    hit = np.full((len(ids),3),-1.)
    ledger = np.zeros((len(ids),0))
    with np.load(dest/'flux.npz') as f:
        parts,vol = f['parts'],f['vol']
    for t in range(99,-1,-1):
        q = faces(g,parts[t,0])
        for v,u in zip(q,ex.flux(vol[t])):
            v += u
        follow(t,q,np.empty((0,1,1,1)),g.volume,g.faces,ids,frac,start,hit,ledger,1.)
    z,_ = locate(g,ids,frac,False)
    z[ids[:,0]<0] = 300.
    depth = z.reshape(len(modes),-1)
    with np.load(dest/'markers.npz') as f:
        np.testing.assert_array_equal(depth[0],f['depth'][:m][j])
        np.testing.assert_array_equal(depth[-1],f['depth'][m:2*m][j])
    rows = []
    for key,d in zip(modes,depth,strict=True):
        rows.append(dict(radial=key[0],angular=key[1],time=key[2],depth=np.average(d,weights=w),
                         z1700=np.average(d>=1700,weights=w),z2100=np.average(d>=2100,weights=w)))
    save(dest/'placement.csv',rows)


if __name__=='__main__':
    run(*sys.argv[1:])
