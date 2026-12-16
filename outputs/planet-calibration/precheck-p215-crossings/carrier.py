"""Short controlled experiment moving stranded surface into a second raster of the same plate."""
import json
from unittest.mock import patch
import numpy as np

from audit import ROOT, BASE, Edges, CubeSphere, near, forced, digest, write, ss
from paired import observe_finish
from scripts.earth_windows import water


def inventory(sim):
    return np.array([sum(np.sum(sim.g.area[p.mask]*getattr(p,k)[p.mask]) for p in sim.plates)
                     for k in ('thick','sed','rock','cold','arc_load')])


def run(start=40):
    e = Edges(CubeSphere(217))
    root = ROOT/'physical'
    records = json.loads((root/BASE/'response.json').read_text())
    transfer, finish = forced.transfer, ss.finish
    rows = []

    def carry(sim, hosts, labels, vectors):
        host, stats = transfer(sim,hosts,labels,vectors)
        departure = e.mid[e.trace(labels)]
        info.update(original_mismatch=stats['mismatch_pct'], added_area=0., departure=departure)
        g = sim.g
        before = inventory(sim)
        at = {p.id:k for k,p in host.items()}
        at.update(getattr(sim,'remnants',{}))
        live = {p.id:p for p in sim.plates}
        spare = {k:live[i] for i,k in at.items() if i in created and i in live and
                 np.array_equal(live[i].Q,host[k].Q)}
        if enabled:
            jobs=[]
            for pl in sim.plates:
                j = np.flatnonzero(pl.mask & (pl.under == 0))
                node = sim._forward_nodes(pl)[j]
                sel = (sim.owner[node]==pl.id) & (labels[node]!=at[pl.id])
                node,j = node[sel], j[sel]
                if not len(node):
                    continue
                interior = near(g,g.xyz[node],departure)>250
                for k in np.unique(labels[node[interior]]):
                    if host[k].id in live:
                        jobs.append((pl,k,j[interior & (labels[node]==k)]))
            for pl,k,j in jobs:
                if k not in spare:
                    spare[k] = sim._new_plate(host[k].axis,host[k].speed)
                    spare[k].Q = host[k].Q.copy()
                    created.add(spare[k].id)
                    at[spare[k].id] = k
                dst = spare[k]
                info['added_area'] += forced.change_host(g,pl,dst,j,np.where(labels==k,dst.id,-1),
                                                         sim._forward_nodes(dst))/1e12
            sim.plates = [p for p in sim.plates if p.mask.any()]
            sim.remnants = {p.id:at[p.id] for p in sim.plates if p.id != host[at[p.id]].id}
        after = inventory(sim)
        np.testing.assert_allclose(before,after,rtol=1.e-7,atol=1.e-3)
        area = diff = 0.
        for pl in sim.plates:
            i = np.flatnonzero(pl.mask & (pl.under == 0))
            area += g.area[i].sum()
            diff += g.area[i[labels[sim._forward_nodes(pl)[i]]!=at[pl.id]]].sum()
        info.update(mismatch=100*diff/area, extra_grids=sum(p.id in created for p in sim.plates))
        return host,stats

    def capture(sim):
        fields = observe_finish(finish,sim)
        i = fields['gone']
        node = fields['node'][i]
        interior = near(sim.g,sim.g.xyz[node],info['departure'])>250
        info.update(interior_lost=fields['removed'][interior].sum()/1e18,
                    interior_matched=fields['removed'][interior & fields['accepted'][i]].sum()/1e18)

    with patch.object(forced,'transfer',carry), patch.object(ss,'finish',capture):
        for enabled in (False,True):
            sim,hosts=forced.resume(root,start,BASE)
            assert digest(sim.state()) == records[250-start]['hash']
            sim.crossing_rule='burial'
            created=set()
            for t in range(start-1,start-7,-1):
                info=dict(secondary=enabled,age=t)
                hosts,stats=forced.drive(sim,hosts,root/'stages',t+1)
                water(sim)
                st=sim.state()
                g=sim.g
                ix=np.flatnonzero(st['new_crust'])
                opened=near(g,g.xyz[ix],info.pop('departure'))>250
                target=forced.load_stage(root/'stages',t,g)[0]
                contacts=e.trace(sim.owner)
                far=near(g,e.mid[contacts],e.mid[e.trace(target)])>250
                info.update(opened=g.area[ix[opened]].sum()/1e12, distant=e.km[contacts[far]].sum(),
                            peak=st['elevation_m'].max(), matched=sim.slab_supply['matched_kg']/1e18)
                rows.append(info)
                print(enabled,t,*(round(info[k],3) for k in ('extra_grids','mismatch','added_area',
                                              'interior_lost','opened','distant','peak')),flush=True)
    write(f'carrier-{start}.csv', rows)


if __name__ == '__main__':
    run()
