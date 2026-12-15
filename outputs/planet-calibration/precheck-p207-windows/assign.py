"""Trace missing prescribed host assignments with no changes to call order."""
import argparse
import json
from contextlib import contextmanager
from unittest.mock import patch

import numpy as np
from planet_grid.fields import nearest_nodes
from scripts.earth_event_atlas import save
from scripts.earth_window_branch import departure
from scripts.earth_windows import OUT,ROOT,forced,reference,digest,water


class Assignment:
    def __init__(self):
        self.rows = []
        self.trace = []
        self.moved = []

    @contextmanager
    def audit(self):
        transfer = forced.transfer
        dispatch = forced.change_host
        def record(g,src,dst,nodes,target,world,**kw):
            self.trace.append((src.id,dst.id,nodes.copy()))
            def witness(old,i,new,j):
                a = g.area[i]/g.area[j]
                d = np.linalg.norm(g.xyz[i]@old.Q.T-g.xyz[j]@new.Q.T,axis=1)
                dx = old.thick[i]*(a-1.)
                self.moved.append(dict(src=old.id,dst=new.id,n=len(i),area=g.area[i].sum()/1e12,
                                       land=g.area[i[old.cont[i]]].sum()/1e12,
                                       step=np.average(d,weights=g.area[i])*g.radius/1e3,
                                       mean=np.average(dx,weights=g.area[i]),mae=np.average(abs(dx),weights=g.area[i])))
            kw['on_move'] = witness
            return dispatch(g,src,dst,nodes,target,world,**kw)
        def classify(s,old,labels,vectors):
            host,info = transfer(s,old,labels,vectors)
            self.inspect(s,host,labels,vectors,info)
            return host,info
        with patch.object(forced,'change_host',record),patch.object(forced,'transfer',classify):
            yield

    def inspect(self,s,hosts,labels,vectors,info):
        g = s.g
        n = g.size
        assigned = {pl.id:k for k,pl in hosts.items()}
        assigned.update(getattr(s,'remnants',{}))
        lookup = np.array([hosts[k].id for k in sorted(hosts)])
        wanted = lookup[np.searchsorted(sorted(hosts),labels)]
        eligible = np.concatenate([nodes+pid*n for pid,dst,nodes in self.trace]+[np.empty(0,int)])
        total = 0.
        for pl in s.plates:
            src = assigned[pl.id]
            local = np.flatnonzero(pl.mask&(pl.under==0))
            total += g.area[local].sum()/1e12
            actual = s._forward_nodes(pl)[local]
            wrong = labels[actual]!=src
            for key in np.unique(labels[actual[wrong]]):
                dst = hosts[key]
                ij = local[labels[actual]==key]
                if not len(ij) or src==key:
                    continue
                pos = g.xyz[ij]@pl.Q.T
                near = nearest_nodes(g,pos@dst.Q)
                adjacent = np.column_stack([near,g.nbr[near]])
                loc = s._forward_nodes(dst)[adjacent]
                legal = (adjacent>=0)&(wanted[loc]==dst.id)
                vacant = legal&~dst.mask[adjacent]
                allowed = np.isin(pl.id*n+ij,eligible)
                seen = s.owner[s._forward_nodes(pl)[ij]]==pl.id
                speed = np.linalg.norm(np.cross(vectors[src]-vectors[key],pos),axis=1)*g.radius/1e3
                # Distance to the nearest legal site of the original stencil.
                categories = np.where(~allowed,'ineligible',
                             np.where(~legal.any(1),'outside',np.where(~vacant.any(1),'occupied','vacant')))
                dist = np.linalg.norm(g.xyz[adjacent]@dst.Q.T-pos[:,None],axis=2)*g.radius/1e3
                closest = np.where(legal,dist,np.inf).min(1)
                for name in np.unique(categories):
                    q = categories==name
                    weights = g.area[ij[q]]/1e12
                    ok = np.isfinite(closest[q])
                    self.rows.append(dict(src=src,dst=key,id=pl.id,reason=name,sites=int(q.sum()),
                        area=weights.sum(),land=weights@pl.cont[ij[q]],owned=weights@seen[q],
                        mean_error=np.average(speed[q],weights=weights),speed_area=weights@speed[q],
                        mean_distance=np.average(closest[q][ok],weights=weights[ok]) if ok.any() else np.nan,
                        under_ocean=weights@(~s.world['cont'][s._forward_nodes(pl)[ij[q]]])))
        area = sum(v['area'] for v in self.rows)
        np.testing.assert_allclose(100*area/total,info['mismatch_pct'],atol=1.e-9)
        print('mismatch',info['mismatch_pct'],'maximum possible improvement',
              100*sum(v['area'] for v in self.rows if v['reason']=='vacant')/total,flush=True)
        for v in self.rows:
            v['global']=total


def run(t,parent):
    if parent and t!=200:
        folder = OUT/'floor-parent-200'
        ref = json.loads((folder/'hashes.json').read_text())
        s,h = forced.resume(ROOT,t,folder)
    else:
        s,h,_ = departure(t)
        ref = reference()
    assert digest(s.state())==ref[str(t)]
    if parent:
        s.parent_frame = 'retain'
    obj = Assignment()
    with obj.audit():
        h,info = forced.drive(s,h,ROOT/'stages',t)
    water(s)
    if not parent or t!=200:
        assert digest(s.state())==ref[str(t-1)]
    else:
        with np.load(OUT/'birth-200-retain/map.npz') as data:
            st = s.state()
            for k,field in (('z','elevation_m'),('c','continental'),('sea','sea_level_m')):
                np.testing.assert_array_equal(data[k],st[field])
    tag = 'parent' if parent else 'control'
    save(OUT/f'unassigned-{tag}-{t}.csv',obj.rows)
    save(OUT/f'assigned-{tag}-{t}.csv',obj.moved)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('ages',nargs='+',type=int)
    p.add_argument('--parent',action='store_true')
    a = p.parse_args()
    for age in a.ages:
        run(age,a.parent)
