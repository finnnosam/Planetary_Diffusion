"""Measure and complete the forward samples missed by a backward weld."""
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import nearest_label
from scripts.earth_forced import STATE,COLUMNS


def match(s,big,small,k,j):
    g=s.g
    live=small.mask&small.cont&(s.owner[s._forward_nodes(small)]==small.id)
    live[j]=False
    source=np.flatnonzero(live)
    dst=np.full(len(source),-1,dtype=int)
    first=dst.copy()
    chosen=np.zeros(len(source),int)
    dist=np.full(len(source),np.nan)
    if not len(source):
        return source,dst,chosen,dist,first
    missing=s._sub_points()[source]
    p=(missing.reshape(-1,3)@small.Q.T)@big.Q
    other=nearest_nodes(g,p).reshape(-1,9)
    reserved=big.mask.copy()
    reserved[k]=True
    candidates=np.where(reserved[other],-1,other)
    enough=(candidates>=0).sum(1)
    first[:]=enough
    pos=p.reshape(-1,9,3)[:,0]
    # Prefer the largest common fraction. Break ties by distance
    # between centres, then by source index, explicitly independent
    # of the order in which the initial readers were found.
    pair,count=np.unique((np.arange(len(source))[:,None]*g.size+other)[candidates>=0],return_counts=True)
    i,cell=divmod(pair,g.size)
    chord=np.linalg.norm(pos[i]-g.xyz[cell],axis=1)
    distance=2.*np.arcsin(np.minimum(1.,chord*.5))*g.radius/1.e3
    for m in np.lexsort((cell,source[i],distance,-count)):
        u,v=i[m],cell[m]
        if dst[u]<0 and not reserved[v]:
            reserved[v]=True
            dst[u]=v
            chosen[u]=count[m]
            dist[u]=distance[m]
    return source,dst,chosen,dist,first


def complete(s,big,small,k,j,moves,apply):
    g=s.g
    src,dst,n,d,available=match(s,big,small,k,j)
    if not len(src):
        return
    pulled=np.bincount(j,weights=g.area[k],minlength=g.size)
    read=(pulled>0)&small.cont
    if read.any():
        lab=np.where(read,np.arange(g.size),-1).astype(np.int64)
        near,_=nearest_label(lab,g.nbr,g.dist)
        link=near[src]
    else:
        # Keep the existing final-island handling where there is no read at all.
        link=np.full(len(src),-1,int)
    weight=np.bincount(link.clip(0),weights=g.area[src],minlength=g.size)
    for i,x in enumerate(src):
        r=link[i]
        sites=dst[i]
        vol=g.area[x]*small.thick[x]/1.e9
        moves.append(dict(old=small.id,new=big.id,src=x,dst=sites,representative=r,under=small.under[x],
            sampled=available[i],coverage=n[i],km=d[i],area=g.area[x]/1.e6,
            volume=vol,thick=small.thick[x],before=(weight[r]+g.area[r])/1.e6 if r>=0 else 0.,
            room=pulled[r]/1.e6 if r>=0 else 0.,landed=g.area[sites]/1.e6 if sites>=0 else 0.,
            old_world=s._forward_nodes(small)[x],new_world=s._forward_nodes(big)[sites] if sites>=0 else -1,
            owner=s.owner[s._forward_nodes(big)[sites]] if sites>=0 else -1))
    if not apply or not read.any():
        return
    use=dst>=0
    old=src[use]
    new=dst[use]
    assert not big.mask[new].any() and not np.isin(new,k).any()
    assert len(np.unique(new))==len(new)
    assert not np.isin(old,j).any()
    for key in STATE:
        getattr(big,key)[new]=getattr(small,key)[old]
    for key in COLUMNS:
        a,b=getattr(small,key),getattr(big,key)
        unrounded=a[old].astype(float)*(g.area[old]/g.area[new])
        b[new]=unrounded
        # Include subnormal sediment. The first 129 Ma relative-only
        # test failed by less than 1e-36 m³ on such a cell.
        stored=b[new]
        assert np.all(np.isfinite(stored))
        err=np.abs(stored.astype(float)-unrounded)
        assert np.all(err<=.5*np.abs(np.spacing(stored).astype(float)))
        np.testing.assert_allclose(g.area[new]@stored,g.area[old]@a[old],rtol=1.e-7,atol=1.e-20)
    big.mask[new]=True
    small.mask[old]=False
    small.cont[old]=False
    assert not small.mask[old].any()
