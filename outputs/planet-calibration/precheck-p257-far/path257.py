"""Flux-following thermal mass samples. No interpolation across a face or random walk."""
import sys
import numpy as np
from run257 import dest,base,L,faces,masks
from paths256 import follow,locate


def sample(d,g,seed):
    rng = np.random.default_rng(seed)
    chosen,weights = [],[]
    for use,num in zip(masks(d),(40000,60000,200000),strict=True):
        ii = np.flatnonzero(use)
        w = d['mass'][ii]
        # Stratified draw from the heat measure, independent within-cell points.
        u = (np.arange(num)+rng.random(num))/num
        chosen.append(ii[np.searchsorted(np.cumsum(w)/w.sum(),u)])
        weights.append(np.full(num,w.sum()/num))
    events,w = np.concatenate(chosen),np.concatenate(weights)
    start = np.floor(d['enter'][events])+rng.random(len(events))
    order = np.argsort(-start)
    events,w,start = events[order],w[order],start[order]
    np.testing.assert_allclose(w.sum(),d['mass'].sum(),rtol=1.e-12)
    assert start.max()<250
    i,j = g.bin(d['cross'][events])
    idx = np.column_stack([np.full_like(i,g.layer),i,j])
    return events,w,start,idx,rng.random(idx.shape)


def run(code,n,seed):
    g = base.Thermal(n,1,L)
    ex = base.Exchange(g)
    folder = dest(code,n)
    with np.load(folder/'source.npz') as f:
        d = dict(f)
    ev,w,start,idx,frac = sample(d,g,seed)
    initial = idx.copy()
    with np.load(folder/'flow.npz') as f:
        p,vol = f['p'],f['vol']
    hit = np.full((len(ev),3),-1.)
    nil = np.empty((0,1,1,1))
    ledger = np.empty((len(ev),0))
    keep = (d['donor'][ev]==902)&(d['host'][ev]==101)
    track = []
    for t in range(249,-1,-1):
        q = faces(g,p[t])
        for a,b in zip(q,ex.flux(vol[t])):
            a += b
        m = np.searchsorted(-start,-t)
        follow(t,q,nil,g.volume,g.faces,idx,frac,start[:m],hit,ledger,1.)
        if t%10==0:
            trace = idx[keep].copy()
            trace[start[keep]<t] = -2
            track.append(trace.astype(np.int16))
        if t%50==0:
            print(code,n,seed,t,m,flush=True)
    depth,pos = locate(g,idx,frac,False)
    depth[idx[:,0]<0] = 300.
    live = idx[:,0]>=0
    ib,jb = g.bin(pos[live])
    np.testing.assert_array_equal(idx[live,1:],np.column_stack((ib,jb)))
    assert np.all(hit[:,0]>=hit[:,1]) and np.all(hit[:,1]>=hit[:,2])
    assert np.all((depth<=1700)|(hit[:,0]>=0))
    np.savez(folder/f'sample-{seed}.npz',ev=ev,w=w,start=start,idx=idx,initial=initial,
             depth=depth,pos=pos,hit=hit,track=track[::-1])


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
