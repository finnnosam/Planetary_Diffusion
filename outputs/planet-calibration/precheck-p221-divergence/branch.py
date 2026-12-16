"""Controlled 40 Ma checkpoint replay. Preserve compact reverse links and ownership."""
import json
import time
from unittest.mock import patch

import numpy as np
from locations import ROOT, OUT, save
from collect import RUN, forced, win
from replay import Record, slab_supply
from links import decode, MIX, SEAM
from planet_grid.fields import nearest_nodes
from scripts.earth_windows import OUT as PRIOR

START = 40


def guarded(g,t,labels,vectors,net,v,incumbent=None):
    """Switch only for a resolved gain in one-step velocity on a network."""
    with np.load(PRIOR/f'network/{t:03}.npz') as f:
        i,k = f['i'],f['label']
    j = np.argsort(net)
    ix = j[np.searchsorted(net[j],i)]
    np.testing.assert_array_equal(net[ix],i)
    ids = np.array(sorted(vectors))
    table = np.array([vectors[h] for h in ids])*g.radius/1e3

    def error(keys):
        slot = np.searchsorted(ids,keys)
        np.testing.assert_array_equal(ids[slot],keys)
        return np.linalg.norm(np.cross(table[slot],g.xyz[i])-v[ix],axis=1)

    gain = error(labels[i])-error(k)
    limit = .5*np.sqrt(g.area[i])/1e3
    ok = gain>limit
    if incumbent is not None:
        ok |= (incumbent[i]==k) & (gain>=-limit)
    labels[i[ok]] = k[ok]


def run(mode):
    path = OUT/mode
    path.mkdir(exist_ok=True)
    expected = {d['age']:d['hash'] for d in json.loads((ROOT/RUN/'response.json').read_text())}
    sim,hosts = forced.resume(ROOT,START,RUN)
    assert win.digest(sim.state())==expected[START]
    sim.__class__ = Record
    g = sim.g
    original,transfer,remove = forced.load_stage,forced.transfer,slab_supply.collect
    net_v = np.full((g.size,3),np.nan)
    rows = []

    def stage(folder,t,g):
        labels,vectors,stats = original(folder,t,g)
        with np.load(folder/f'{t:03}.npz') as d:
            net,v = d['network'],d['velocity']
        net_v.fill(np.nan)
        net_v[net] = v
        old = labels.copy()
        if mode!='control':
            incumbent = None
            if mode=='persist':
                by_id = {p.id:k for k,p in hosts.items()}
                by_id.update(sim.remnants)
                table = np.full(max(max(by_id),sim.owner.max())+1,-1,dtype=int)
                for p,k in by_id.items():
                    table[p] = k
                incumbent = table[sim.owner]
            guarded(g,t,labels,vectors,net,v,incumbent)
        row['changed_mkm2'] = g.area[old!=labels].sum()/1e12
        boundary = (g.nbr>=0)&(labels[:,None]!=labels[g.nbr])
        row['boundary_km'] = .796*np.sqrt(g.area[boundary.any(1)]).sum()/2e3
        return labels,vectors,stats

    def assign(sim,hosts,labels,vectors):
        updated,info = transfer(sim,hosts,labels,vectors)
        lookup = {p.id:k for k,p in updated.items()}
        lookup.update(sim.remnants)
        valid = np.isfinite(net_v).all(1)
        area = err = 0.
        for p in sim.plates:
            j = np.flatnonzero(p.mask & (p.under==0))
            nodes = sim._forward_nodes(p)[j]
            ok = valid[nodes]
            w = g.area[j[ok]]/1e12
            idx = nodes[ok]
            vel = np.cross(vectors[lookup[p.id]],g.xyz[idx])*g.radius/1e3
            area += w.sum()
            err += w@np.linalg.norm(vel-net_v[idx],axis=1)
        row.update(net_mkm2=area,velocity_error=err/area,transfer_mkm2=info['transfer_km2']/1e6)
        return updated,info

    def removal(s,pl,wn,hidden,gone):
        removed.append(np.flatnonzero(gone)+pl.id*g.size)
        return remove(s,pl,wn,hidden,gone)

    def store(t,**kw):
        plates = sorted(sim.plates,key=lambda p:p.id)
        np.savez_compressed(path/f'{t:03}.npz',live=np.diff(win.keys(sim).astype('i4'),prepend=np.int32(0)),
                            ids=[p.id for p in plates],Q=[p.Q for p in plates],**kw)

    store(START)
    begin = time.monotonic()
    with patch.object(forced,'load_stage',stage),patch.object(forced,'transfer',assign),patch.object(slab_supply,'collect',removal):
        for age in range(START-1,-1,-1):
            row = dict(older=age+1)
            sim.blocks,sim.weld,sim.moves,removed = [],[],[],[]
            hosts,_ = win.advance(sim,hosts,None,age+1,ROOT)
            state = sim.state()
            if mode=='control':
                assert win.digest(state)==expected[age]
            row.update(water=win.water(sim),peak=np.max(state['elevation_m']))
            blocks = [decode(g,b) for b in sim.blocks]
            extra = {f'{i}_{k}':v for i,b in enumerate(blocks) for k,v in vars(b).items()}
            if age==0:
                extra.update(reader=sim.reader,z=state['elevation_m'])
            moves = np.concatenate(sim.moves+[np.empty((2,0))],axis=1).astype('i4')
            assert removed
            store(age,moves=moves,entered=np.diff(sim.entered.astype('i4'),prepend=np.int32(0)),
                  removed=np.concatenate(removed),count=len(blocks),**extra)
            rows.append(row)
            if age%5==0 or age==39:
                print(mode,age,round(time.monotonic()-begin,1),row,flush=True)
                save(OUT/(mode+'.csv'),rows)


if __name__=='__main__':
    import sys
    assert sys.argv[1] in ('control','guard','persist')
    run(sys.argv[1])
