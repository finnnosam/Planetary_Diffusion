"""Recover the categorical surface and independently check its crust budget.

Each ordered block runs once during a retirement and is inverted in reverse order.
One source can feed several cells. A stacked destination keeps its top identity.
"""
from dataclasses import dataclass

import numpy as np

from replay import CACHE, LEDGER, OUT, nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.graphops import nearest_label
from scripts.earth_event_paths import find

MIX, SEAM, CARRY, RETAIN, SPLIT, ORPHAN = 1, 2, 4, 8, 16, 32
FIELDS = ('mask','cont','orog','born','thick')


@dataclass
class Links:
    dst: np.ndarray
    src: np.ndarray
    flags: np.ndarray

    def reverse(self, keys, flags):
        if not len(self.dst):
            return
        idx,match = find(self.dst,keys)
        ix = idx[match]
        flags[match] |= self.flags[ix]
        keys[match] = self.src[ix]


def shares(g,d):
    # Recompute the area split, including material folded in from unread columns.
    j,k = d['j'],d['k']
    cont = d['donor_cont']
    area = g.area
    read = np.bincount(j,weights=area[k],minlength=g.size)
    mix = np.zeros(g.size,bool)
    amount = np.zeros(g.size)
    amount[j[cont]] = d['donor_thick'][cont]*area[j[cont]]
    missed = d['orphan']
    if missed.size and cont.any():
        lab = np.full(g.size,-1,'i8')
        lab[j[cont]] = j[cont]
        near,_ = nearest_label(lab,g.nbr,g.dist)
        to = near[missed]
        assert (to>=0).all()
        np.add.at(amount,to,d['missing']*area[missed])
        mix[to] = True
    height = amount[j]/read[j]
    np.testing.assert_allclose(height[cont],d['share'][cont],rtol=1e-10,atol=1e-10)
    return np.where(cont,height,d['donor_thick']),mix[j]&cont


def decode(g,d):
    nodes,k,j = d['nodes'],d['k'],d['j']
    base = int(d['dst'])*g.size
    donor = int(d['src'])*g.size
    carry = 'filled' in d
    state = {f:d['pre_'+f].copy() for f in FIELDS}
    src = base+nodes
    flags = np.full(nodes.size,RETAIN,'u1')
    ki = np.searchsorted(nodes,k)
    assert d['donor_mask'].all()
    if carry:
        expect = nearest_nodes(g,(g.xyz[j]@d['from_Q'].T)@d['to_Q'])
        np.testing.assert_array_equal(expect,k)
        first = np.zeros(len(k),bool)
        first[np.unique(k,return_index=True)[1]] = True
        take = first & ~(state['mask'][ki]&state['cont'][ki])
        np.testing.assert_array_equal(k[take],d['filled'])
        height = d['donor_thick']*(g.area[j]/g.area[k])
        merged = np.zeros(len(k),bool)
        stack = ~take
    else:
        expect = nearest_nodes(g,(g.xyz[k]@d['to_Q'].T)@d['from_Q'])
        np.testing.assert_array_equal(expect,j)
        take = ~state['mask'][ki] | (~state['cont'][ki]&d['donor_cont'])
        np.testing.assert_array_equal(take,d['take'])
        height,merged = shares(g,d)
        stack = ~take & d['donor_cont'] & state['cont'][ki]
    # A direct or carried reader replaces an empty cell or an oceanic column.
    target = ki[take]
    for f in FIELDS:
        state[f][target] = d['donor_'+f][take]
    state['thick'][target] = height[take]
    src[target] = donor+j[take]
    flags[target] = CARRY if carry else 0
    flags[ki[merged & take]] |= MIX|ORPHAN
    if not carry:
        flags[ki[take & (np.bincount(j)[j]>1)]] |= SPLIT
        # Seam fill precedes stacking. Copy the identity already resolved above.
        seam,source = d['seam'],d['source']
        a,b = (np.searchsorted(nodes,v) for v in (seam,source))
        assert not state['mask'][a].any() and state['mask'][b].all()
        src[a] = src[b]
        flags[b] |= SPLIT
        flags[a] = flags[b]|SEAM
        for arr in state.values():
            arr[a] = arr[b]
        land = state['cont'][b]
        if land.any():
            area = g.area[nodes]
            parents = np.unique(b[land])
            added = np.bincount(b[land],weights=area[a[land]],minlength=len(nodes))
            thick = state['thick']
            thick[parents] = thick[parents]*(area[parents]/(area[parents]+added[parents]))
            thick[a[land]] = thick[b[land]]
    # Keep the existing top, even for a carry with several simultaneous donors.
    flags[ki[stack]] |= MIX
    np.add.at(state['thick'],ki[stack],height[stack].astype(state['thick'].dtype))
    for name,values in state.items():
        np.testing.assert_array_equal(values,d['post_'+name],err_msg=name)
    touched = np.isin(nodes,k)
    if not carry:
        touched |= np.isin(nodes,d['seam'])
    return Links((base+nodes)[touched],src[touched],flags[touched])


def read_blocks(g,t,cache):
    with np.load(LEDGER/f'{t:03}.npz') as f:
        data = dict(f)
    assert str(data['digest'])==str(cache['digest'])
    blocks = []
    for i in range(int(data['count'])):
        d = {k.split('_',1)[1]:v for k,v in data.items() if k.startswith(f'{i}_')}
        blocks.append(decode(g,d))
    covered = np.unique(np.concatenate([b.dst for b in blocks]+[np.empty(0,'i4')]))
    np.testing.assert_array_equal(covered,np.unique(cache['weld']))
    return blocks,data['removed']


if __name__=='__main__':
    g = CubeSphere(217)
    for path in sorted(LEDGER.glob('*.npz')):
        t = int(path.stem)
        with np.load(CACHE/path.name) as d:
            blocks,_ = read_blocks(g,t,d)
        if blocks:
            print(t,len(blocks),sum(len(b.src) for b in blocks))
