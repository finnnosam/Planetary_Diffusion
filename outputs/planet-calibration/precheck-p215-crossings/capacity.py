"""Inspect the material left behind by prescribed assignment after normal transfers."""
import json
import numpy as np

from audit import ROOT, BASE, Edges, CubeSphere, near, forced, digest, write
from planet_grid.fields import nearest_nodes


def audit(sim, hosts, root, age, e):
    sim.owner = sim.material_owner
    del sim.material_owner
    g = sim.g
    labels, vectors, _ = forced.load_stage(root/'stages', age, g)
    host, stats = forced.transfer(sim, hosts, labels, vectors)
    keys = np.array(sorted(host))
    dest = np.array([host[k].id for k in keys])[np.searchsorted(keys, labels)]
    byid = {p.id:p for p in host.values()}
    effective = {p.id:p.id for p in sim.plates}
    for i,k in getattr(sim,'remnants',{}).items():
        effective[i] = host[k].id
    total = 0.
    fields = []
    for pl in sim.plates:
        sites = np.flatnonzero(pl.mask & (pl.under == 0))
        total += g.area[sites].sum()
        w = sim._forward_nodes(pl)[sites]
        ix = dest[w] != effective[pl.id]
        for k in np.unique(dest[w[ix]]):
            use = ix & (dest[w] == k)
            old, node = sites[use],w[use]
            dst = byid[k]
            target = nearest_nodes(g,(g.xyz[old]@pl.Q.T)@dst.Q)
            # Test capacity in up to two rings without changing any column.
            ring = np.column_stack((target, g.nbr[target]))
            wide = np.column_stack((ring,g.nbr[ring].reshape(len(ring),-1)))
            valid = (wide >= 0) & (dest[sim._forward_nodes(dst)[wide]] == k)
            vac = valid & ~dst.mask[wide]
            # A resident can be displaced one hop if it is exposed and a neighbouring
            # vacancy exists. The middle and destination both have to be in territory.
            bridge = valid[:,1:9] & dst.mask[ring[:,1:]] & (dst.under[ring[:,1:]] == 0)
            push = bridge & vac[:,9:].reshape(-1,9,8)[:,1:].any(2)
            fields.append(dict(node=node, area=g.area[old], eligible=sim.owner[node]==pl.id,
                               cont=pl.cont[old], occupied=dst.mask[target], buried=dst.under[target]>0,
                               vacancy=vac[:,:9].any(1), push=push.any(1), two=vac.any(1)))
    f = {k:np.concatenate([r[k] for r in fields]) for k in fields[0]}
    a = f.pop('area')
    np.testing.assert_allclose(100*a.sum()/total,stats['mismatch_pct'])
    inside = near(g,g.xyz[f.pop('node')],e.mid[e.trace(labels)])>250
    for group,mask in [('all',np.ones(len(a),bool)),('interior',inside),('margin',~inside)]:
        yield dict(age=age, group=group, area_mkm2=a[mask].sum()/1.e12,
                   **{k:100*a[v & mask].sum()/a[mask].sum() for k,v in f.items()})


def run():
    root=ROOT/'physical'
    records=json.loads((root/BASE/'response.json').read_text())
    e = Edges(CubeSphere(217))
    rows=[]
    for t in (2,40,200):
        sim, hosts=forced.resume(root,t,BASE)
        assert digest(sim.state()) == records[250-t]['hash']
        for row in audit(sim,hosts,root,t,e):
            rows.append(row)
            print(t,row['group'],*(round(x,2) for x in list(row.values())[2:]))
    write('capacity.csv',rows)


if __name__=='__main__':
    run()
