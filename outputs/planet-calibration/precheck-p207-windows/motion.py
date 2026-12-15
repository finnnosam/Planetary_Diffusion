"""Replay network assignments and inspect actual motions after material transfer."""
import argparse
from contextlib import contextmanager
import json
from unittest.mock import patch

import numpy as np

from scripts.earth_event_atlas import coords
from scripts.earth_windows import ROOT,CACHE,OUT,forced,reference
from scripts.earth_window_branch import simulate


@contextmanager
def motion(candidate):
    original, transfer = forced.load_stage,forced.transfer
    current = {}

    def stage(folder,t,g):
        u,vec,stats = original(folder,t,g)
        with np.load(folder/f'{t:03}.npz') as f:
            net,v = f['network'],f['velocity']
            omega,ids = f['omega'],f['ids']
        if candidate:
            with np.load(OUT/f'network/{t:03}.npz') as d:
                u[d['i']] = d['label']
        current['net'],current['speed'] = net,v
        m = np.isfinite(v).all(1)
        if m.any():
            pred = np.cross(omega[np.searchsorted(ids,u[net[m]])],g.xyz[net[m]])*g.radius/1e3
            stats['network_error_km_myr'] = np.average(np.linalg.norm(pred-v[m],axis=1),weights=g.area[net[m]])
        return u,vec,stats

    def assign(sim,hosts,labels,vectors):
        updated,info = transfer(sim,hosts,labels,vectors)
        g = sim.g
        table = np.full((g.size,3),np.nan)
        table[current['net']] = current['speed']
        x,y = coords(g.xyz)
        belt = (x>=70)&(x<100)&(y>=20)&(y<45)
        total = np.zeros((2,3))
        lookup = {p.id:k for k,p in updated.items()}
        lookup.update(getattr(sim,'remnants',{}))
        mask = np.isfinite(table).all(1)
        for p in sim.plates:
            j = np.flatnonzero(p.mask & (p.under==0))
            w = sim._forward_nodes(p)[j]
            active = mask[w]
            w,j = w[active],j[active]
            predicted = np.cross(vectors[lookup[p.id]],g.xyz[w])*g.radius/1e3
            errors = np.linalg.norm(predicted-table[w],axis=1)
            for row,m in enumerate((np.ones(len(w),bool),belt[w])):
                a = g.area[j[m]]/1e12
                total[row] += [a.sum(),a@errors[m],a@(labels[w[m]]!=lookup[p.id])]
        for key, (area,error,wrong) in zip(('global','belt'),total):
            info[key+'_net_area'] = area
            info[key+'_net_error'] = error/area if area else None
            info[key+'_net_wrong'] = wrong
        return updated,info

    with patch.object(forced,'load_stage',stage),patch.object(forced,'transfer',assign):
        yield


def run(age,candidate,until):
    label = 'motion' if candidate else 'closest'
    if candidate and not (OUT/f'closest-{age}/regions.csv').exists():
        raise ValueError('Run the unchanged control first')
    simulate(f'{label}-{age}',age,until,stages=lambda:motion(candidate),
             belt=True,keep=(80,60,50,40,30,20,10,5),collect_maps=True,
             expect=reference() if not candidate else None)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('--until',type=int,default=0)
    p.add_argument('--arm',choices=['closest','motion','pair'],default='pair')
    args = p.parse_args()
    for candidate in ([False,True] if args.arm=='pair' else [args.arm=='motion']):
        run(args.age,candidate,args.until)
