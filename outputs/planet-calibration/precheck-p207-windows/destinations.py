"""Follow buried donors to collision credit and the addresses that receive that credit."""
import argparse
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.fields import nearest_nodes
from scripts.earth_windows import CACHE,OUT
from scripts.earth_event_paths import find,previous
from scripts.earth_event_atlas import coords,save
from scripts.earth_event_ranges import LONGITUDES


def world(g,f,key):
    v = key>=0
    j = np.full(len(key),-1)
    ids = np.searchsorted(f['ids'],key[v]//g.size)
    assert np.array_equal(f['ids'][ids],key[v]//g.size)
    xyz = np.einsum('ijk,ik->ij',f['Q'][ids],g.xyz[key[v]%g.size])
    j[v] = nearest_nodes(g,xyz)
    return j


def follow(g,d,e):
    t = d['age']
    begin,end = t.max(),t.min()
    arrivals = np.full(len(t),-1)
    incoming = e['age']
    active = np.full(len(incoming),-1)
    edges = np.full(len(incoming),-1)
    first_lost = np.full(len(active),-1)
    first_move = np.full(len(active),-1)
    first_burial = np.full(len(active),-1)
    dates = range(int(begin)+4,-1,-1)
    data = {}
    for age in dates:
        with np.load(CACHE/f'address-{age:03}.npz') as f:
            data[age] = {k:f[k] for k in ('ids','Q','live','buried','entered','moves') if k in f}
    for age in range(int(end),int(begin)+1):
        selected = t==age
        keys = d['key'][selected]
        for j in range(4):
            f = data[age+j]
            present = find(np.cumsum(f['entered']),keys)[1]
            keys[~present] = -1
            keys = previous(keys,f['moves'])
            keys[~find(np.cumsum(data[age+j+1]['live']),keys)[1]] = -1
        arrivals[selected] = world(g,data[age+4],keys)
    for age in range(int(begin),-1,-1):
        f = data[age]
        if 'moves' in f:
            src,dst = f['moves']
            if len(src):
                order = np.argsort(src)
                ix,match = find(src[order],active)
                first_move[match&(first_move<0)] = age
                active[match] = dst[order[ix[match]]]
            active[~find(np.cumsum(f['entered']),active)[1]] = -1
        born = incoming==age
        active[born] = e['destination'][born]
        active[born&e['disappears']] = -1
        active[~find(np.cumsum(f['live']),active)[1]] = -1
        first_lost[(active<0)&(incoming>=age)&(first_lost<0)] = age
        first_burial[np.isin(active,f['buried'])&(first_burial<0)] = age
        if born.any():
            edges[born] = world(g,f,active[born])
    endpos = world(g,data[0],active)
    return dict(start=arrivals),dict(first_move=first_move,first_burial=first_burial,
          lost=first_lost,address=edges,terminal=active,modern=endpos,buried=np.isin(active,data[0]['buried']))


def analyse(age):
    folder = OUT/f'collision-{age}'
    g = CubeSphere(217)
    x,y = coords(g.xyz)
    d = dict(np.load(folder/'donors.npz'))
    e = dict(np.load(folder/'deliveries.npz'))
    dplus,eplus = follow(g,d,e)
    d.update(dplus)
    e.update(eplus)
    np.savez_compressed(folder/'tracks.npz',**dplus,**eplus)
    index = d['age']*g.size+d['impact']
    out = e['age']*g.size+e['impact']
    groups,inv = np.unique(index,return_inverse=True)
    dst = np.searchsorted(groups,out)
    np.testing.assert_array_equal(out,groups[dst])
    c = d['crust']+d['cover']
    contact = (np.isin(d['donor'],[501,801])&(d['receiving']==301))|(
        (d['donor']==301)&np.isin(d['receiving'],[501,801]))
    origin = d['impact']
    reached = e['site']
    site = e['modern']
    rows = []
    for name,vol in [('continental',c),('pair',c*contact),('others',d['scraped']+d['arc'])]:
        full = np.bincount(inv,weights=vol)
        additions = full[dst]*e['weight']
        np.testing.assert_allclose(additions.sum(),vol.sum(),rtol=1e-9)
        key = e['destination']
        unique,found = np.unique(e['age']*(1<<32)+key.astype('i8'),return_inverse=True)
        height = np.bincount(found,weights=additions)[found]/(g.area[key%g.size]/1e9)
        for lon in LONGITUDES:
            def wide(w):
                return (x[w]>=lon-2)&(x[w]<lon+2)&(y[w]>=5)&(y[w]<40)&(w>=0)
            def belt(w):
                return wide(w)&(y[w]>=26)&(y[w]<36)
            for window,base in [('wide',wide(origin)),('belt',belt(origin))]:
                v = np.bincount(inv,weights=vol*base)[dst]*e['weight']
                assert np.isclose(v.sum(),vol[base].sum())
                u = v>0
                if not u.any():
                    continue
                def quantile(q):
                    use = np.argsort(e['cost_km'][u])
                    weights = np.cumsum(v[u][use])
                    return e['cost_km'][u][use[np.searchsorted(weights,weights[-1]*q)]]
                def total(m):
                    return v[m].sum()/1e6
                angles = np.where(site>=0,y[site],np.nan)
                row = dict(kind=name,lon=lon,window=window,volume=v.sum()/1e6,donors=int((base&(vol>0)).sum()),
                           four_step_belt=vol[base&belt(d['start'])].sum()/1e6,
                           four_step_known=vol[base&(d['start']>=0)].sum()/1e6,
                           impact_belt=vol[base&belt(origin)].sum()/1e6,
                           impact_north=vol[base&(y[origin]>=36)].sum()/1e6,
                           impact_south=vol[base&(y[origin]<26)].sum()/1e6,
                           spread_belt=total(belt(reached)),spread_north=total(y[reached]>=36),
                           spread_south=total(y[reached]<26),spread_off_strip=total(~wide(reached)),
                           distance50=quantile(.5),distance90=quantile(.9),under100=total(e['cost_km']<100),
                           over1200=total(e['cost_km']>1200),tall=total((key>=0)&(height>10000)),
                           unread=total(key<0),disappearing=total(e['disappears']),
                           raster_belt=total(belt(e['address'])),moved=total(e['first_move']>=0),
                           ever_buried=total(e['first_burial']>=0),lost=total(e['lost']>=0),
                           modern_covered=total(e['buried']),modern_belt=total(belt(site)),
                           modern_north=total(angles>=36),modern_south=total(angles<26))
                rows.append(row)
                if window=='wide' and name=='continental':
                    print(lon,'volume / hits / spread / transferred / lost / modern belt / median / p90',
                          *[round(float(row[k]),3) for k in ('volume','impact_belt','spread_belt','moved',
                                                            'lost','modern_belt','distance50','distance90')])
    save(folder/'routes.csv',rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--age',type=int,default=30)
    analyse(parser.parse_args().age)
