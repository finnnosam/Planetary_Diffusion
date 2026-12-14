"""Fixed modern subregions and individual minimax paths through the control."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import priority_flood
from scripts.earth_event_atlas import boxes, coords, low, main_water, references, save
from scripts.earth_event_paths import history, surfaces
from scripts.earth_event_replay import OUT


def subregions(g, j):
    x, y = coords(g.xyz[j])
    b = boxes(x, y)
    au, am, pa = (b[k] & low(references(g)[j]) for k in ('Australia', 'Amazon', 'Parana'))
    # Geographic windows, not drainage divides. The point in each one is
    # chosen in reference space, without looking at any simulated depth.
    return {'Eyre': (au & (x >= 133) & (y >= -30) & (y < -22), 137, -28),
            'Murray': (au & (x >= 133) & (y < -30), 143, -34),
            'Gulf': (au & (x >= 133) & (y >= -22), 141, -18),
            'West': (au & (x < 133), 122, -20),
            'Amazon_west': (am & (x < -60), -66, -4),
            'Amazon_east': (am & (x >= -60), -54, -2),
            'Chaco': (pa & (y >= -28), -59, -24),
            'Parana_south': (pa & (y < -28), -59, -32)}


def run():
    g = CubeSphere(217)
    with np.load(OUT/'paths.npz') as p:
        j, live, world = p['modern'], p['live'], p['world']
    x, y = coords(g.xyz)
    a = g.area[j]/1e12
    regions = subregions(g, j)
    anchors = {}
    for name, (mask, lon, lat) in regions.items():
        distance = ((x[j]-lon)*np.cos(np.radians(lat)))**2+(y[j]-lat)**2
        anchors[name] = np.argmin(np.where(mask & live.all(axis=0), distance, np.inf))
    rows = []
    for t in range(250, -1, -1):
        with np.load(history(t)) as d:
            z, spill = surfaces(g, d)
            sea = float(d['sea_level_m'])
            fields = {k: d[k] for k in ('crust_thickness_m', 'sediment_m', 'dynamic_topography_m', 'thermal')}
        main = main_water(z, g)
        deep = z < -1500
        s = priority_flood(z, deep & main, np.zeros(g.size, bool), g.nbr, 0.) if (deep & ~main).any() else spill
        w = world[t]
        for name, (mask, lon, lat) in regions.items():
            q = mask & live[t]
            node = anchors[name]
            i = w[node]
            # When the sample itself limits access there is no separate sill.
            sites = np.array([i]) if z[i] == s[i] else np.flatnonzero(z == s[i])
            gate = sites.item() if len(sites) == 1 else -1
            row = dict(age=t, basin=name, area=a[q].sum(), raw=a[q & (z[w] <= 0)].sum(),
                       marine=a[q & (spill[w] <= 0)].sum(), main=a[q & main[w]].sum(),
                       bed=np.average(z[w[q]], weights=a[q])+sea, sea=sea,
                       anchor=j[node], x=x[i], y=y[i], z=z[i], sill=s[i],
                       gate=gate, gate_x=x[gate] if gate >= 0 else np.nan,
                       gate_y=y[gate] if gate >= 0 else np.nan, gate_datum=s[i]+sea)
            row.update({k: np.average(v[w[q]], weights=a[q]) for k, v in fields.items()})
            rows.append(row)
    save(OUT/'basins.csv', rows)


if __name__ == '__main__':
    run()
