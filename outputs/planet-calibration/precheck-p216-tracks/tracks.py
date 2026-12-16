"""Trace surviving column addresses backward and measure the effect of regridding."""
import json

import numpy as np

from collect import ROOT, RUN, CACHE, OUT
from reference import seeds
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_paths import find, previous


def distance(x,y):
    return 12742*np.arcsin(np.clip(np.linalg.norm(x-y, axis=-1)*.5,0,1))


def apply(r, xyz):
    return np.einsum('ijk,ik->ij',r,xyz)


def trace(*, resolve=None, out=OUT):
    cells, xyz = seeds()
    g = CubeSphere(217)
    hashes = {d['age']:d['hash'] for d in json.loads((ROOT/RUN/'response.json').read_text())}
    rows = []
    for age in range(251):
        with np.load(CACHE/f'{age:03}.npz') as data:
            d = {k:data[k] for k in data.files if k not in ('z','cont')}
        assert str(d['digest']) == hashes[age]
        if age < 250:
            reader = d['reader'].cumsum()
        if age == 0:
            key = reader[nearest_nodes(g, xyz)]
        idx, live = find(d['live'].cumsum(), key)
        key = np.where(live,key,-1)
        slot = np.searchsorted(d['ids'],key//g.size)
        pos = apply(d['Q'][slot],g.xyz[key%g.size])
        pos[~live] = np.nan
        if age == 0:
            virtual = pos.copy()
            anchored = xyz.copy()
            anchored[~live] = np.nan
        else:
            virtual[~live] = np.nan
            anchored[~live] = np.nan
            jump = distance(pos, back)
            same = live & ~rows[-1]['moved']
            np.testing.assert_allclose(jump[same], 0, atol=1e-6)
            rows[-1]['jump'] = jump.astype('f4')
        surface = np.zeros(len(key), bool)
        if age < 250:
            surface[live] = reader[nearest_nodes(g,pos[live])] == key[live]
        else:
            # Initial grids start in the world frame.
            np.testing.assert_allclose(d['Q'],np.broadcast_to(np.eye(3),d['Q'].shape),atol=1e-10)
            surface = live.copy()
        row = dict(key=key.astype('i4'), host=np.where(live,d['host'][slot],-1).astype('i4'),
                   pos=pos, virtual=virtual, anchored=anchored.astype('f4'), surface=surface,
                   hidden=live & np.unpackbits(d['buried'])[idx].astype(bool), sea=float(d['sea']),
                   moved=np.zeros(len(key),bool), weld=np.zeros(len(key),bool),
                   jump=np.full(len(key), np.nan, 'f4'))
        rows.append(row)
        if resolve is not None:
            row['ancestry'] = np.zeros(len(key),'u1')
        if age == 250:
            break
        before = d['before'][slot]
        back = apply(before,g.xyz[key%g.size])
        virtual = apply(before,apply(d['Q'][slot].transpose(0,2,1),virtual))
        anchored = apply(before,apply(d['Q'][slot].transpose(0,2,1),anchored))
        old = previous(key,d['moves'])
        valid = find(d['entered'].cumsum(),key)[1]
        if resolve is None:
            row['weld'] = np.isin(old,d['weld'])
            valid &= ~row['weld']
        else:
            valid &= resolve(g,age,d,key,old,row)
        row['moved'] = old != key
        key = np.where(valid,old,-1)
        if age%25 == 0:
            print(age,live.sum(),surface.sum(),row['hidden'].sum(),row['weld'].sum())
    np.savez_compressed(out/'tracks.npz',cells=cells,**{k:np.stack([r[k] for r in rows]) for k in rows[0]})


if __name__ == '__main__':
    trace()
