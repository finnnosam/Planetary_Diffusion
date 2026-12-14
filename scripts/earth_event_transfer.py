"""Separate aliasing, volume and exposure at a prescribed plate birth."""
import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_event_atlas import boxes, coords, low, references, save
from scripts.earth_event_paths import find, history, surfaces
from scripts.earth_event_replay import OUT, ROOT, forced


def inventory(g, d, prefix):
    area = g.area[d[prefix+'key'] % g.size]/1e12
    return {group+'_'+name: area[q]@d[prefix+name][q].astype(float)
            for group, q in [('continent', d[prefix+'cont']), ('ocean', ~d[prefix+'cont'])]
            for name in ('crust', 'sed')}  # thousand km³


def audit(g, p, t, target, arm):
    with np.load(history(t)) as f:
        src = dict(f)
    path = history(t-1) if arm == 'forced' else OUT/arm/f'{t-1:03}.npz'
    with np.load(path) as f:
        dst = dict(f)
    before = inventory(g, src, 'out_')
    after = inventory(g, dst, 'in_')
    delta = {k+'_km3': 1e3*(after[k]-v) for k, v in before.items()}
    n = g.size
    parent = np.flatnonzero(src['host'] == 701).item()
    pid = src['ids'][parent]
    child = np.flatnonzero(dst['host'] == target)[-1]
    dest = dst['ids'][child]
    # All independently eligible continental donors on the dominant grid.
    labels, _, _ = forced.load_stage(ROOT/'stages', t, g)
    keys = src['out_key']
    w = nearest_nodes(g, g.xyz@src['Q'][parent].T)
    owned = (src['plate_id'][w] == pid) & (labels[w] == target)
    pool = keys[(keys//n == pid) & src['out_cont'] & (src['out_under'] == 0) & owned[keys % n]]
    x, y = dst['moves']
    q = (x//n == pid) & (y//n == dest)
    x, y = x[q], y[q]
    footprints = boxes(*coords(g.xyz[p['modern']]))
    ref = low(references(g)[p['modern']])
    _, spill = surfaces(g, dst)
    for name in ['territory']+(['Australia'] if t == 200 else ['Amazon', 'Parana']):
        donors = pool if name == 'territory' else np.intersect1d(pool, p['key'][t, footprints[name] & ref])
        pair = np.isin(x, donors)
        a, b = x[pair], y[pair]
        i, ok = find(keys, a)
        j, moved = find(dst['in_key'], b)
        if not (ok & moved).all():
            raise ValueError('Missing transfer')
        u, live = find(dst['out_key'], b)
        old, new = g.area[a % n]/1e12, g.area[b % n]/1e12
        change = dst['in_crust'][j]-src['out_crust'][i]
        # Follow the new sites, including donors without a modern descendant.
        loc = nearest_nodes(g, g.xyz[b % n]@dst['Q'][child].T)
        yield dict(age=t, arm=arm, scope=name, eligible=len(donors), transferred=len(a),
                   area_before=old.sum(), area_after=new.sum(),
                   mae_m=np.average(abs(change), weights=old), mean_m=np.average(change, weights=old),
                   moved_crust_delta_km3=1e3*(new@dst['in_crust'][j]-old@src['out_crust'][i]),
                   moved_sed_delta_km3=1e3*(new@dst['in_sed'][j]-old@src['out_sed'][i]),
                   hidden=old[live & (dst['out_under'][u] > 0)].sum(), lost=old[~live].sum(),
                   wet=old[spill[loc] <= 0].sum(), **delta)


if __name__ == '__main__':
    g = CubeSphere(217)
    with np.load(OUT/'paths.npz') as d:
        p = {k: d[k] for k in ['modern', 'key']}
    save(OUT/'transfer.csv', [row for age, plate, arm in [(200, 801, 'forced'), (200, 801, 'parent-200'),
                                                         (200, 801, 'retain-200'), (145, 201, 'forced')]
                              for row in audit(g, p, age, plate, arm)])
