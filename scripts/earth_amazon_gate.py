"""One-step factorial reads of the Amazon breach using the live, verified surface solver."""
import copy

import numpy as np

from planet_landscape.graph_landscape import priority_flood
from scripts.earth_event_atlas import boxes, coords, low, main_water, references, save
from scripts.earth_event_paths import history, surfaces
from scripts.earth_event_replay import OUT, ROOT, forced, Traced


def gate(g, p):
    with np.load(history(40)) as d:
        z, spill = surfaces(g, d)
    j = p['modern']
    q = boxes(*coords(g.xyz[j]))['Amazon'] & low(references(g)[j])
    w = p['world'][40]
    basin = q & (z[w] <= 0) & (spill[w] > 0)
    # Use the deepest closing-day sample, then keep that same reader.
    node = np.flatnonzero(basin)[np.argmin(z[w[basin]])]
    return q, node


def measure(g, p, q, node, t, label, z, sea):
    w = p['world'][t]
    a = g.area[p['modern']]/1e12
    ocean = main_water(z, g)
    seed = z < -1500.
    spill = priority_flood(z, seed & ocean, np.zeros(g.size, bool), g.nbr, 0.)
    k = np.flatnonzero(z == spill[w[node]])[0]
    x, y = coords(g.xyz[[k]])
    return dict(age=t, label=label, sea=sea, pool=z[w[node]], gate=k, lon=x[0], lat=y[0],
                sill=z[k], datum=z[k]+sea, raw=a[q & (z[w] <= 0)].sum(), main=a[q & ocean[w]].sum(),
                marine=a[q & (surfaces(g, dict(elevation_m=z))[1][w] <= 0)].sum())


def analyse():
    sim, hosts = forced.resume(ROOT, 40, OUT/'51')
    g = sim.g
    with np.load(OUT/'paths.npz') as d:
        p = {k: d[k] for k in ('world', 'modern')}
    q, node = gate(g, p)
    rows = []
    for t in range(49, 33, -1):
        with np.load(history(t)) as d:
            for label, key, level in [('pre', 'before', 'before_sea'), ('forced', 'elevation_m', 'sea_level_m')]:
                rows.append(measure(g, p, q, node, t, label, d[key].astype(float), float(d[level])))
    for mode in ['time', '201', '801', 'outlets']:
        with np.load(OUT/f'{mode}-40/039.npz') as d:
            rows.append(measure(g, p, q, node, 39, mode, d['elevation_m'].astype(float), float(d['sea_level_m'])))
    sim.__class__ = Traced
    sim.record, sim.moves = {}, []
    forced.drive(sim, hosts, ROOT/'stages', 40)
    with np.load(history(39)) as d:
        np.testing.assert_array_equal(sim.state()['elevation_m'], d['elevation_m'])
    # Factor the spatial reach of the solid changes without touching a live ledger.
    frozen = copy.copy(sim)
    frozen.sea_level = sim.loading_sea_level
    w = sim.world
    k = next(r['gate'] for r in rows if r['age'] == 39 and r['label'] == 'forced')
    near = g.xyz@g.xyz[k] >= np.cos(300e3/g.radius)
    for label, restore in [('repeat', False), ('undo_all', True), ('undo_local', near), ('undo_remote', ~near)]:
        z, _, level = frozen.surface(w['thick']-restore*sim.record['cut'], w['sed']-restore*sim.record['deposit'])
        if label == 'repeat':
            np.testing.assert_array_equal(z, sim._surface[1])
        rows.append(measure(g, p, q, node, 39, label, z, level))
    save(OUT/'gate.csv', rows)


if __name__ == '__main__':
    analyse()
