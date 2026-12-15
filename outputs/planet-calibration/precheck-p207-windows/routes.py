"""Shared basin outlets, bottlenecks of the other routes and fixed-site relief."""
import heapq
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import priority_flood
from scripts.earth_event_atlas import coords,save,main_water
from scripts.earth_windows import OUT


def path(g,z,seed,i):
    """Shortest walk from the site to a permanent offshore node at minimum spill height."""
    h = priority_flood(np.asarray(z,dtype=float),seed,np.zeros(g.size,bool),g.nbr,0.)
    seen = set()
    q = [(0.,int(i),-1)]
    pred = np.full(g.size,-1)
    while q:
        cost,j,k = heapq.heappop(q)
        if j in seen:
            continue
        seen.add(j)
        pred[j] = k
        if seed[j]:
            nodes = []
            while j>=0:
                nodes.append(j)
                j = pred[j]
            assert z[nodes].max()==h[i]
            return np.array(nodes[::-1]),h[i]
        for w,d in zip(g.nbr[j],g.dist[j]):
            if w>=0 and w not in seen and z[w]<=h[i]:
                heapq.heappush(q,(cost+d,int(w),j))
    raise ValueError('No path')


def main():
    g = CubeSphere(217)
    initial = np.load(OUT/'erosion-206-Amazon-23/maps.npz')
    after = np.load(OUT/'erosion-206-Amazon-22/maps.npz')
    np.testing.assert_array_equal(initial['z'],after['before'])
    maps = dict(at23=initial['before'],pre22=initial['pre'],at22=after['before'],pre21=after['pre'],at21=after['z'])
    with np.load(OUT/'paths.npz') as p:
        readers = p['world'][:,8429]
    x,y = coords(g.xyz)
    seed = np.logical_and.reduce([main_water(z,g)&(z<-1500.) for z in maps.values()])
    rows = []
    data = []
    for key in ('at23','at22','at21'):
        age = int(key[-2:])
        origin = readers[age]
        route,spill = path(g,maps[key],seed,origin)
        for j,k in enumerate(route):
            data.append(dict(route=key,step=j,site=k,lon=x[k],lat=y[k],**{v:h[k] for v,h in maps.items()},
                             store22=initial['sed'][k],cut22=initial['cut'][k],
                             store21=after['sed'][k],cut21=after['cut'][k]))
        for k,h in maps.items():
            gate = route[h[route].argmax()]
            rows.append(dict(route=key,use=k,site=gate,lon=x[gate],lat=y[gate],spill=h[gate],
                             dry=(h[route]>0).sum(),**{v:z[gate] for v,z in maps.items()},
                             store22=initial['sed'][gate],cut22=initial['cut'][gate],
                             store21=after['sed'][gate],cut21=after['cut'][gate]))
            print(key,k,gate,round(x[gate],2),round(y[gate],2),round(float(h[gate]),2),
                  (h[route]>0).sum(),round(float(initial['sed'][gate]),1),round(float(after['sed'][gate]),1))
    save(OUT/'routes.csv',rows)
    save(OUT/'route-sites.csv',data)


if __name__=='__main__':
    main()
