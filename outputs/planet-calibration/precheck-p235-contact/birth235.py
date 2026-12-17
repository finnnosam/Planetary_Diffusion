"""Expand recorded loss addresses through rewelds, nine-point ocean resampling and hole donors."""
import csv
import numpy as np
from contact235 import OUT, OLD, ROOT, BASE, win, nearest_nodes, save, coords
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.graphops import fill_label_gaps
from scripts.earth_event_paths import previous, find
from links import Links


def sources():
    with (OLD/'sources.csv').open() as f:
        rows = list(csv.DictReader(f))
    return {k:np.array([r[k]=='True' if k in ('pulse','in_box','mid') else float(r[k])
                        for r in rows]) for k in rows[0]}


def rotate(g,fs,addr):
    idx = np.searchsorted(fs['ids'],addr//g.size)
    q = fs['Q'][idx]
    return np.einsum('ijk,ik->ij',q,g.xyz[addr%g.size]),q


def trace():
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    n = g.size
    from types import SimpleNamespace
    sub = win.Driven._sub_points(SimpleNamespace(g=g))
    d = sources()
    with np.load(ROOT/'initial.npz') as f:
        age,owner = f['ages'],f['owner']
    targets = (d['down']*n+d['site']).astype(int)
    src,key,weight = np.empty(0,int),np.empty(0,int),np.empty(0,float)
    done,steps,tracks = [],[],[]
    for t in range(int(d['confirmation'].min()),251):
        with np.load(BASE/f'{t:03}.npz') as f:
            # Active rows represent discrete ocean age contributions before this inverse step.
            if len(key):
                assert find(f['live'].cumsum(),key)[1].all()
                if t%5==0:
                    p,_ = rotate(g,f,key)
                    tracks.append(np.column_stack([np.full(len(key),t),src,key,weight,*coords(p)]))
            if t==250:
                assert (owner[key%n]==key//n).all()
                done.append(np.column_stack([src,np.full(len(key),t),key,weight,t+age[key%n],*coords(g.xyz[key%n])]))
                break
            entered = f['entered'].cumsum()
            created = ~find(entered,key)[1]|np.isin(key,f['removed'])
            # Reverse hole fills before reversing world reads. A hole copies
            # the first valid neighbour, which can itself have just activated.
            if created.any():
                reader = f['reader'].cumsum()
                own = fill_label_gaps(np.where(reader<0,-1,reader//n),g.nbr,g.dist)[0]
                i = np.flatnonzero(created)
                p,_ = rotate(g,f,key[i])
                world = nearest_nodes(g,p)
                hole = own[world]!=key[i]//n
                k = i[hole]
                if len(k):
                    nb = g.nbr[key[k]%n]
                    donor = n*(key[k]//n)+nb[np.arange(len(k)),np.argmax(nb>=0,axis=1)]
                    steps.append(np.column_stack([src[k],np.full(len(k),t),weight[k],key[k],donor,np.ones(len(k))]))
                    key[k] = donor
                    created[k] = ~find(entered,donor)[1]|np.isin(donor,f['removed'])
                i = np.flatnonzero(created)
                if len(i):
                    p,Q = rotate(g,f,key[i])
                    w = nearest_nodes(g,p)
                    j = reader[w]
                    gap = j<0
                    k = i[gap]
                    if len(k):
                        done.append(np.column_stack([src[k],np.full(len(k),t),key[k],weight[k],
                                                     np.full(len(k),t),*coords(g.xyz[w[gap]])]))
                    k = i[~gap]
                    # World composition samples a live 3x3 stencil at 1/3 spacing.
                    # The archive lacks historical crust-type masks for every raster.
                    # Treat live ocean neighbours as candidates and validate against actual ages.
                    if len(k):
                        b = np.einsum('ikj,ijl->ikl',sub[w[~gap]],Q[~gap])
                        cand = nearest_nodes(g,b.reshape(-1,3)).reshape(-1,9)+n*(key[k]//n)[:,None]
                        cand = np.where(find(entered,cand)[1],cand,j[~gap,None])
                        child = np.repeat(k,9)
                        dest = cand.ravel()
                        steps.append(np.column_stack([src[child],np.full(len(child),t),weight[child]/9,
                                                      key[child],dest,np.zeros(len(child))]))
                        src = np.r_[src[~created],src[child]]
                        weight = np.r_[weight[~created],weight[child]/9]
                        key = np.r_[key[~created],dest]
                    else:
                        key,src,weight = key[~created],src[~created],weight[~created]
            insert = np.flatnonzero(d['confirmation']==t)
            src = np.r_[src,insert]
            key = np.r_[key,targets[insert]]
            weight = np.r_[weight,np.ones(len(insert))]
            assert find(entered,key)[1].all(),t
            key = previous(key,f['moves'])
            flags = np.zeros(len(key),'u1')
            for j in reversed(range(int(f['count']))):
                Links(*(f[f'{j}_{k}'] for k in ('dst','src','flags'))).reverse(key,flags)
            # Combine the same component within a single trace, keeping other losses separate.
            if created.any():
                code,idx = np.unique(src*2**32+key,return_inverse=True)
                weight = np.bincount(idx,weight)
                src,key = divmod(code,2**32)
            if t%25==0:
                print(t,len(key),flush=True)
    z = np.vstack(done)
    np.testing.assert_allclose(np.bincount(z[:,0].astype(int),z[:,3]),1.)
    np.savez_compressed(OUT/'provenance.npz',origins=z,steps=np.vstack(steps),tracks=np.vstack(tracks))


if __name__=='__main__':
    trace()
