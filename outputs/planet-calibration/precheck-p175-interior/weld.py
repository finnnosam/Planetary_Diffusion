"""Paired single-step interventions on a retiring plate's volume shares."""
import json
import sys
from unittest.mock import patch

import numpy as np
from pathway import OUT, ROOT, REF, resume, drive, original_return, verify
from scripts import earth_forced as driver
from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import nearest_label
from spike import CENTER


def footprint(s, small, k, j, big):
    """Each donor contributes its volume once, apportioned over overlapping target areas."""
    g = s.g
    a = g.area
    pulled = np.bincount(j,weights=a[k],minlength=g.size)
    eligible = (pulled>0)&small.cont
    owned = (s.owner[s._forward_nodes(small)]==small.id)&small.mask
    ids = np.flatnonzero(eligible|(owned&small.cont))
    if not eligible.any():
        if len(ids):
            raise ValueError('No destination for continental material')
        return None
    # Index by source centre on the receiving grid to match the existing weld API.
    lookup = np.full(g.size,-1)
    lookup[k[small.cont[j]]] = j[small.cont[j]]
    sub = s._sub_points()[ids].reshape(-1,3)@small.Q.T@big.Q
    probes = nearest_nodes(g,sub).reshape(-1,9)
    destinations = lookup[probes]
    count = (destinations>=0).sum(1)
    missed = count==0
    if missed.any():
        labels = np.where(eligible,np.arange(g.size),-1).astype(np.int64)
        nearest,_ = nearest_label(labels,g.nbr,g.dist)
        destinations[missed,0] = nearest[ids[missed]]
        count[missed] = 1
    source,subpoint = np.nonzero(destinations>=0)
    dest = destinations[source,subpoint]
    area = (a[ids]/count)[source]
    mapped = np.bincount(dest,weights=area,minlength=g.size)
    print('sources, unread, no overlap, area ratio max', len(ids),int((pulled[ids]==0).sum()),
          int(missed.sum()),round((mapped[eligible]/pulled[eligible]).max(),2))
    return ids, source, dest, area, pulled


def remap(s, small, k, j, big, sh):
    data = footprint(s,small,k,j,big)
    if data is None:
        return
    ids,source,dest,area,pulled = data
    for name,prev in sh.items():
        column = getattr(small,name)[ids].astype(float)
        volume = np.bincount(dest,weights=column[source]*area,minlength=s.g.size)
        target = (column*s.g.area[ids]).sum()
        np.testing.assert_allclose((prev*pulled).sum(),target,rtol=1e-10)
        np.testing.assert_allclose(volume.sum(),target,rtol=1e-10)
        np.divide(volume,pulled,out=prev,where=pulled>0)


def exchange(s,small,k,j,big,sh):
    """Cancel local area excesses and deficits within a neighbourhood before stacking."""
    g = s.g
    area = g.area
    pulled = np.bincount(j,weights=area[k],minlength=g.size)
    eligible = (pulled>0)&small.cont
    own = (s.owner[s._forward_nodes(small)]==small.id)&small.mask
    ids = np.flatnonzero(eligible|(own&small.cont))
    if not len(ids):
        return
    supply = np.zeros(g.size)
    supply[ids] = area[ids]
    demand = np.where(eligible,pulled,0.)
    keep = np.minimum(supply,demand)
    supply -= keep
    demand -= keep
    transfers = []
    for ring in (1,2):
        rows = np.flatnonzero(supply>0)
        sites = g.nbr[rows]
        if ring==2:
            sites = np.where(sites[:,:,None]>=0,g.nbr[sites],-1).reshape(len(rows),64)
        # Shortest edges first, each pair consumes only remaining supply and capacity.
        u,v = np.nonzero((sites>=0)&(demand[sites]>0))
        js = sites[u,v]
        order = np.argsort(((g.xyz[rows[u]]-g.xyz[js])**2).sum(1),kind='stable')
        for i,b in zip(rows[u][order],js[order]):
            vol = min(supply[i],demand[b])
            if vol>0:
                supply[i] -= vol
                demand[b] -= vol
                transfers.append((i,b,vol))
    lab = np.where(eligible,np.arange(g.size),-1)
    near,_ = nearest_label(lab,g.nbr,g.dist)
    for i in np.flatnonzero(supply>0):
        assert near[i]>=0
        transfers.append((i,near[i],supply[i]))
    if not transfers:
        return
    src,dst,mass = np.asarray(transfers).T
    src,dst = src.astype(int),dst.astype(int)
    for name,prev in sh.items():
        h = getattr(small,name).astype(float)
        volume = keep*h+np.bincount(dst,weights=h[src]*mass,minlength=g.size)
        np.testing.assert_allclose(volume.sum(),(prev*pulled).sum(),rtol=1e-10)
        np.divide(volume,pulled,out=prev,where=pulled>0)


def parallel(s,hosts,age):
    transfer,change = driver.transfer,driver.change_host
    pairs = {}
    def shifted(g,src,*args):
        return 0. if src in pairs else change(g,src,*args)
    def joined(sim,current,labels,vectors):
        mapped,stats = transfer(sim,current,labels,vectors)
        for pl,dst in pairs.items():
            key = next(i for i,p in mapped.items() if p is dst)
            alias = -pl.id-1
            mapped[alias] = pl
            vectors[alias] = vectors[key]
        return mapped,stats
    with (patch.object(s,'merge',lambda big,small:pairs.update({small:big})),
          patch.object(driver,'change_host',shifted),patch.object(driver,'transfer',joined)):
        return drive(s,hosts,ROOT/'stages',age+1)


@original_return()
def study(age,case):
    s,hosts = resume(age+1)
    rows = [json.loads(line) for line in (REF/'history.jsonl').read_text().splitlines()]
    verify(s,age+1,rows)
    old = s._merge_shares
    def assign(small,k,j,free,big):
        sh,take = old(small,k,j,free,big)
        if case=='footprint':
            remap(s,small,k,j,big,sh)
        elif case=='exchange':
            exchange(s,small,k,j,big,sh)
        elif case!='original':
            raise ValueError(case)
        print('merge',small.id,big.id,round(small.thick[small.mask].max()),round(sh['thick'].max()))
        return sh,take
    s._merge_shares = assign
    trace = {}
    def watch(name,callback):
        original = getattr(s,name)
        def record(*a,**kw):
            result = original(*a,**kw)
            callback(result)
            return result
        setattr(s,name,record)
    watch('_world_from',lambda _:trace.update(read=s.world['thick'].copy(),sed=s.world['sed'].copy()))
    watch('_erode',lambda r:trace.update(before=s.z_last.copy(),cut=-r[0],deposit=r[1]))
    hosts,change = parallel(s,hosts,age) if case=='parallel' else drive(s,hosts,ROOT/'stages',age+1)
    if case=='original':
        verify(s,age,rows)
    trace.update(final=s._surface[1],cover=s.world['sed'],crust=s.world['thick'])
    a = s.g.area
    near = s.g.xyz@s.g.xyz[CENTER] > np.cos(450e3/s.g.radius)
    def km3(v):
        return round(float(a@v/1e9))
    print('step',age,case,'transfer balance km3',change['crust_delta_km3'],change['sediment_delta_km3'])
    print('maxima global, in 450 km, summit')
    for k,v in trace.items():
        print(k,round(v.max()),round(v[near].max()),round(v[CENTER]))
    print('cut, stripped, deposited km3',km3(trace['cut']),km3(np.maximum(-trace['deposit'],0.)),
          km3(np.maximum(trace['deposit'],0.)))
    np.savez_compressed(OUT/f'{case}-{age}.npz',**trace)


if __name__=='__main__':
    for case in sys.argv[2:] or ['original','footprint']:
        study(int(sys.argv[1]),case)
