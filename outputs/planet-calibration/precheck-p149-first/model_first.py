"""Pass 149 (journal 207): the model's rifted margin counted once (first readings), against the margin the 'earth'
splits booked (pass 148's replays) and against Earth's first readings (earth_first.json).

At each 10 Myr reading t, the instrument's margin nodes (planet_reviews.rift_production: continental, beside floor
<= 10 Myr old, > 300 km from subduction). Each node is moved back to t - 10 with its plate: world = Q local, so
x(t - 10) = Q(t - 10) Q(t)^T x(t); a plate born in (t - 10, t] uses its parent's Q at t - 10 (a split copies it),
followed up the chain of births. Nearest node j; a repeat if j lay at t - 10 on floor <= 10 Myr old or within one
ring of it, else a first reading.
  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p149-first\\model_first.py <arm dir> [seeds] [--no-booked]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_reviews.crust_review import run_params
from planet_tectonics.breakup import production_per_mkm2

HERE = Path(__file__).parent
args = [a for a in sys.argv[1:] if not a.startswith('--')]
arm = Path(args[0])
seeds = [int(s) for s in args[1].split(',')] if len(args) > 1 else list(range(1001, 1007))
booked_on = '--no-booked' not in sys.argv
g = CubeSphere(217); nb = g.nbr; ok = nb >= 0; sp = float(np.sqrt(g.area.mean()))/1e3
earth = {-r['t_ma']: r for r in json.loads((HERE/'earth_first.json').read_text())}


def nbv(m):
    return np.any(np.where(ok, m[np.where(ok, nb, 0)], False), 1)


def snap(sd, t):
    with np.load(sd/'snapshots'/f't{t:+07.1f}.npz') as z:
        d = {k: z[k] for k in ('continental', 'ocean_age_myr', 'boundary_type', 'plate_id')}
    d['Q'] = {r['id']: np.array(r['Q']) for r in json.loads((sd/'snapshots'/f't{t:+07.1f}-plates.json').read_text())}
    return d


def read(sd, t, prev, cur, parent):
    cont = cur['continental'].astype(bool); age = cur['ocean_age_myr'].astype(float)
    young = (~cont) & np.isfinite(age) & (age <= 10.)
    sz = cur['boundary_type'] == 2
    near = gl.distance_to(sz, nb, g.dist, 400e3) <= 300e3 if sz.any() else np.zeros(g.size, bool)
    keep = cont & nbv(young) & ~near
    pa = prev['ocean_age_myr'].astype(float)
    yp = (~prev['continental'].astype(bool)) & np.isfinite(pa) & (pa <= 10.)
    zone = yp | nbv(yp)
    first = traced = 0
    for k in np.unique(cur['plate_id'][keep]):
        ix = np.flatnonzero(keep & (cur['plate_id'] == k))
        a = int(k)
        while a not in prev['Q'] and a in parent:
            a = parent[a]
        if a not in prev['Q'] or int(k) not in cur['Q']:
            continue
        j = fields.nearest_nodes(g, g.xyz[ix]@cur['Q'][int(k)]@prev['Q'][a].T)
        traced += ix.size; first += int((~zone[j]).sum())
    n = int(keep.sum())
    fs = first/traced if traced else 1.
    return n*sp, n*fs*sp, traced, n, g.area[cont].sum()/1e12


med = {'first / booked': [], 'all / booked': [], 'first / Earth first': [], 'all / Earth all': [], 'first share': []}
out = {}
for s in seeds:
    sd = arm/f'seed{s}'
    ev = json.loads((sd/'stats.json').read_text())['event_list']
    parent = {e['new_plate']: e['plate'] for e in ev if 'new_plate' in e}
    if booked_on:
        spl = [x for x in json.loads((HERE.parent/'precheck-p148-splits'/f'splits-seed{s}.json').read_text())['splits']
               if x['L_km'] > 0]
    rows = []
    prev = snap(sd, -250)
    for t in range(-240, 1, 10):
        cur = snap(sd, t)
        al, fi, tr, n, A = read(sd, t, prev, cur, parent)
        bk = sum(x['L_km'] for x in spl if t-10 < x['t'] <= t) if booked_on else np.nan
        e = earth.get(t, {})
        rows.append({'t': t, 'all_km': al, 'first_km': fi, 'traced': tr, 'nodes': n, 'cont_mkm2': A, 'booked_km': bk,
                     'earth_all_km': e.get('all_km_myr', 0)/e.get('cont_mkm2', 1)*A*10,
                     'earth_first_km': e.get('first_km_myr', 0)/e.get('cont_mkm2', 1)*A*10,
                     'table_km': production_per_mkm2(t-5+250)*A*10})
        prev = cur
    out[s] = rows
    w = [r for r in rows if r['t'] > -150]
    S = {k: sum(r[k] for r in w) for k in ('all_km', 'first_km', 'booked_km', 'earth_all_km', 'earth_first_km', 'traced', 'nodes')}
    if booked_on:
        med['first / booked'].append(S['first_km']/S['booked_km']); med['all / booked'].append(S['all_km']/S['booked_km'])
    med['first / Earth first'].append(S['first_km']/S['earth_first_km']); med['all / Earth all'].append(S['all_km']/S['earth_all_km'])
    med['first share'].append(S['first_km']/S['all_km'])
    print(f"seed {s} (-150 ... 0 Myr): all {S['all_km']/1e3:.0f}k km, first {S['first_km']/1e3:.0f}k, booked "
          f"{S['booked_km']/1e3:.0f}k; Earth for this continent all {S['earth_all_km']/1e3:.0f}k, first "
          f"{S['earth_first_km']/1e3:.0f}k; traced {S['traced']}/{S['nodes']}")
    for r in rows:
        print(f"   {r['t']:+5d}: all {r['all_km']:6.0f} first {r['first_km']:6.0f} booked {r['booked_km']:6.0f} | Earth all "
              f"{r['earth_all_km']:6.0f} first {r['earth_first_km']:6.0f} km  traced {r['traced']}/{r['nodes']}")
print('six-seed medians, -150 ... 0 Myr: ' + '; '.join(f"{k} {np.median(v):.2f} ({', '.join(f'{x:.2f}' for x in v)})"
                                               for k, v in med.items() if v))
allw = [r for s in out for r in out[s]]
print('whole run (-250 ... 0), all seeds: first / Earth first '
      f"{sum(r['first_km'] for r in allw)/sum(r['earth_first_km'] for r in allw):.2f}, all / Earth all "
      f"{sum(r['all_km'] for r in allw)/sum(r['earth_all_km'] for r in allw):.2f}")
(HERE/f'model_first-{arm.parent.name}.json').write_text(json.dumps({str(k): v for k, v in out.items()}, indent=1))
