"""Recover the same modern sites separately through both complete histories."""
import sys
import numpy as np

from run228 import OUT, ARMS, OUTPUTS
from links import Links, MIX, SEAM
from measure import bins
from maps228 import CACHE
from scripts.earth_event_paths import find, previous
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere

POINTS = OUTPUTS/'earth-lowering-224'/'points.npz'


def backward(key,record):
    """Undo host moves then ordered welds. Reject ambiguous predecessors."""
    entered = find(record['entered'].cumsum(),key)[1]
    removed = np.isin(key,record['removed'])
    old = previous(key,record['moves'])
    flags = np.zeros(len(key),'u1')
    for i in reversed(range(int(record['count']))):
        Links(*(record[f'{i}_{k}'] for k in ('dst','src','flags'))).reverse(old,flags)
    reason = np.select([~entered,removed,(flags&MIX)!=0,(flags&SEAM)!=0],[1,2,3,4],default=0)
    return np.where(reason==0,old,-1),reason


def position(g,record,key):
    live = find(record['live'].cumsum(),key)[1]
    key = np.where(live,key,-1)
    slot = np.searchsorted(record['ids'],key//g.size)
    np.testing.assert_array_equal(record['ids'][slot[live]],key[live]//g.size)
    xyz = np.einsum('ijk,ik->ij',record['Q'][slot],g.xyz[key%g.size])
    xyz[~live] = np.nan
    return key,xyz


def trace(arm,start=0,*,points=POINTS,destination=OUT,history=OUT,cache=CACHE,map_column=None):
    if map_column is None:
        map_column = ARMS.index(arm)+1
    g = CubeSphere(217)
    with np.load(points) as p:
        site,xyz,cells = p['site'],p['xyz'],p['cells']
    modern = nearest_nodes(g,xyz)
    n = len(site)
    out = {k:np.full((251,n),np.nan) for k in ['ground','raw','marine']}
    out.update(pos=np.full((251,n,3),np.nan),key=np.full((251,n),-1,dtype='i4'),
               sea=np.full(251,np.nan),exact=np.zeros((251,n),bool),
               site=site,stop=np.zeros(n,'u1'))
    for t in range(start,251):
        with np.load(history/arm/f'{t:03}.npz') as d:
            if t<250:
                reader = d['reader'].cumsum()
            if t==start:
                key = reader[modern]
            key,pos = position(g,d,key)
            live = key>=0
            out['stop'][(out['stop']==0)&~live] = 5
            j = nearest_nodes(g,pos[live])
            out['key'][t],out['pos'][t] = key,pos
            out['ground'][t,live] = d['z'][j].astype(float)+d['sea']
            out['sea'][t] = d['sea'].item()
            if t%5==0:
                ix = bins(pos[live]) if t else cells[live]
                with np.load(cache/f'{t:03}.npz') as maps:
                    out['raw'][t,live],out['marine'][t,live] = maps['z'][:,map_column,:][:,ix]
            if t<250:
                out['exact'][t,live] = reader[j]==key[live]
                key,why = backward(key,d)
                mark = live&(why!=0)
                out['stop'][mark] = why[mark]
            else:
                np.testing.assert_allclose(d['Q'],np.broadcast_to(np.eye(3),d['Q'].shape),atol=1.e-10)
                out['exact'][t] = live
            if t%50==0:
                print(arm,t,int(live.sum()),flush=True)
    assert not np.any(np.diff((out['key'][start:]>=0).astype(int),axis=0)>0)
    if not start:
        np.savez_compressed(destination/(arm+'-tracks.npz'),**out)
    return out


if __name__=='__main__':
    trace(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 0)
