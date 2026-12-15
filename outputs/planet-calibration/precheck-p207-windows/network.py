"""Compare nearest host with a connected partition grown by velocity agreement."""
import heapq
from pathlib import Path

import numpy as np

from planet_grid.jit import njit
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_atlas import coords,save
from scripts.earth_windows import ROOT,OUT,forced


@njit(cache=True)
def grow(label, rigid, valid, net, table, xyz, speed, nbr, dist):
    """Frontier with the smallest worst velocity residual so far. Ties by distance."""
    n = len(label)
    solution = label.copy()
    for i in net:
        if valid[i]:
            solution[i] = -1
    queue = [(0.,0.,0,0)]
    queue.pop()
    for i in net:
        if not valid[i]:
            continue
        for j in nbr[i]:
            if j>=0 and rigid[j]:
                heapq.heappush(queue,(0.,0.,int(j),int(label[j])))
    done = np.zeros(n,np.bool_)
    while queue:
        cost,d,i,k = heapq.heappop(queue)
        if done[i]:
            continue
        solution[i] = k
        done[i] = True
        u,v,w = table[k]
        for j0 in range(nbr.shape[1]):
            j = nbr[i,j0]
            if j<0 or solution[j]>=0:
                continue
            x,y,z = xyz[j]
            a,b,c = speed[j]
            err = (v*z-w*y-a)**2+(w*x-u*z-b)**2+(u*y-v*x-c)**2
            heapq.heappush(queue,(max(cost,err),d+dist[i,j0],int(j),k))
    unresolved = solution<0
    solution[unresolved] = label[unresolved]
    return solution, unresolved


def length(g,u):
    # Same isotropic boundary proxy on the two spherical maps.
    m = (g.nbr>=0) & (u[:,None]!=u[g.nbr])
    return .796*np.sqrt(g.area[m.any(axis=1)]).sum()/2e3


def stage(g,t,inside,path):
    with np.load(ROOT/f'stages/{t:03}.npz') as data:
        ids, raw, om = data['ids'],data['owner'],data['omega']
        net, v = data['network'],data['velocity']
        with np.load(ROOT.parent/f'earth-motion-198-conserved/stages/{t:03}.npz') as old:
            for k in data:
                np.testing.assert_array_equal(data[k],old[k],err_msg=f'{t} {k}')
    u,vec,info = forced.load_stage(ROOT/'stages',t,g)
    rigid = np.isin(raw,ids)
    valid = np.zeros(g.size,bool)
    valid[net] = np.isfinite(v).all(1)
    table = np.zeros((ids.max()+1,3))
    table[ids] = om*g.radius/1e3
    speed = np.zeros((g.size,3))
    speed[net] = v
    new,unresolved = grow(u,rigid,valid,net.astype(np.int64),table,g.xyz,speed,g.nbr,g.dist)
    np.testing.assert_array_equal(new[~valid],u[~valid])
    np.testing.assert_array_equal(np.unique(new),ids)
    i = np.flatnonzero(new!=u)
    np.savez_compressed(path/f'{t:03}.npz',i=i.astype('i4'),label=new[i].astype('i4'))
    row = dict(age=t, changed=g.area[i].sum()/1e12,unreached=int(unresolved.sum()))
    for name,label in [('before',u),('after',new)]:
        row[name+'_km'] = length(g,label)
        for k,m in [('global',valid),('belt',valid&inside)]:
            pred = np.cross(table[label[m]],g.xyz[m])
            err = np.linalg.norm(pred-speed[m],axis=1)
            row[f'{k}_area'] = g.area[m].sum()/1e12
            row[f'{name}_{k}'] = np.average(err,weights=g.area[m]) if len(err) else np.nan
    if info['network_error_km_myr'] is not None:
        np.testing.assert_allclose(row['before_global'],info['network_error_km_myr'])
    return row


def census():
    g = CubeSphere(217)
    x,y = coords(g.xyz)
    inside = (x>=70)&(x<100)&(y>=20)&(y<45)
    path = OUT/'network'
    path.mkdir(exist_ok=True)
    rows = []
    for t in range(240,0,-1):
        rows.append(stage(g,t,inside,path))
        if t%30==0:
            print(t,'Ma',flush=True)
    save(path/'velocity-error.csv',rows)
    for start in (240,85,51,30):
        for key in ('global','belt','km'):
            r = [v for v in rows if v['age']<=start and np.isfinite(v[f'before_{key}'])]
            if not r:
                continue
            a = [v.get(key+'_area',1.) for v in r]
            b,c = [np.average([v[f'{arm}_{key}'] for v in r],weights=a) for arm in ('before','after')]
            print(start,key,b,c,c/b)


if __name__=='__main__':
    census()
