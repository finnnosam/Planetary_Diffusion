"""Identify the material below apparent collisions on the descending domain."""
import csv
from collections import Counter
from trace239 import OUT, ARMS, IDS, CubeSphere, ss, np, save
from planet_tectonics.params import COLLISION
from compare235 import regions


def read(name):
    with (OUT/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def layers(g,d,i):
    # Reverse the nearest read into the list of losing ocean sites,
    # recorded after transfers and before the consumption mask was applied.
    support = np.zeros(len(i),int)
    for p in IDS:
        if f'Q{p}' not in d:
            continue
        if dict(d['aliases']).get(p,p)!=5:
            continue
        site = ss.nearest_nodes(g,g.xyz[i]@d[f'Q{p}'])
        hidden = d['site'][d['down']==p]
        support += p*np.isin(site,hidden)
    return support


def collision(d):
    return ((d['owner']==5)&(d['b_other']==42)&(d['btype']==COLLISION)&(d['conv_rate']>0)&
            (d['material_owner']==42)&d['cont'])


def main():
    g = CubeSphere(217)
    west = regions(g.xyz)['Andes']
    steps = [r for r in read('steps') if r['arm']=='footprint' and r['stage']!='middle']
    stats = []
    for t in range(41,-1,-1):
        rows = [r for r in steps if int(r['age'])==t]
        for name in ARMS:
            with np.load(OUT/name/f'{t}.npz') as f:
                d = {k:f[k] for k in ('owner','material_owner','b_other','btype','cont','conv_rate','trench',
                                      'cells','donor','host','rate','aliases','down','site','Q5','Q59') if k in f}
            pair = west&(d['owner']==5)&(d['b_other']==42)&(d['conv_rate']>0)
            mask = collision(d)
            i = np.flatnonzero(mask)
            support = np.zeros(g.size,int)
            support[i] = layers(g,d,i)
            add = i[support[i]>0]
            stats.append(dict(arm=name,t=t,pair=pair.sum(),trench=(pair&d['trench']).sum(),
                              collision=(pair&(d['btype']==COLLISION)).sum(),override=(west&mask).sum(),
                              hidden=(west&(support>0)).sum()))
            if name!='footprint' or not rows:
                continue
            n = np.array([int(r['node']) for r in rows])
            hi = np.array([int(r['pair'].split('-')[1]) for r in rows])
            # Augment only the lookup. Keep the original cell's measured rate.
            cells = np.r_[d['cells'],add]
            hit,dist,reach = ss.match_trenches(g,n,np.full(len(n),5),hi,cells,np.r_[d['donor'],d['owner'][add]],
                                               np.r_[d['host'],d['b_other'][add]],d['conv_rate'][cells],1.)
            for j,r in enumerate(rows):
                k = int(r['swap_cell'])
                r.update(override=int(mask[k]),support=int(support[k]),new=int(dist[j]<=reach[j]),
                         newcell=cells[hit[j]] if hit[j]>=0 else -1,owner=d['owner'][k],material=d['material_owner'][k],
                         other=d['b_other'][k],kind=d['btype'][k],speed=d['conv_rate'][k]*1000)
    save(OUT/'edges.csv',stats)
    save(OUT/'lookup.csv',steps)
    matched = {}
    for r in steps:
        if int(r['swap_ok']):
            matched.setdefault((r['site'],r['t']),r)
    print('restored by exchange',len(matched),Counter((r['override'],r['support']) for r in matched.values()))
    print('augmented',len({(r['site'],r['t']) for r in steps if r['new']}))


if __name__=='__main__':
    main()
