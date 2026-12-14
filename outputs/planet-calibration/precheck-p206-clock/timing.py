"""One-cycle timing check. Stream scalars only, never save a trajectory.

From the project root, set PYTHONPATH=. and NUMBA_NUM_THREADS=2.
Run timing.py control, then timing.py arc.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_reviews.crust_review import run_params
from planet_reviews.geography import Geo, marine_surface, wmedian
from planet_tectonics.plates import PlateSim
from scripts.earth_event_atlas import boxes, coords, references, low
from scripts.earth_event_replay import forced, OUT, ROOT
from scripts.plate_checkpoint import _read
from scripts.preview_branch import DEVELOPMENT, check, digest

CACHE = OUTPUTS/'planet-calibration/preview-20261213-135605-039548'
DEST = OUTPUTS/'mantle-timing-206'


def sample(sim, st):
    g, m = sim.g, sim.mantle
    interior = distance_to(~st['continental'], g.nbr, g.dist, 301e3) >= 300e3
    random = m._knots_at(m.unplaced, sim.t)
    # Hold the mask, slab field and plate orientations fixed for this paired difference.
    rule = m.p['residual_time']
    try:
        m.p['residual_time'] = 'arc' if rule == 'ease' else 'ease'
        other = m._knots_at(m.unplaced, sim.t)
    finally:
        m.p['residual_time'] = rule
    air = m.topography(sim.t)
    return dict(z=st['elevation_m'], marine=marine_surface(st['elevation_m'], g)[0],
                air=air, random=random, other_air=air-random+other, other_random=other,
                plate=st['plate_id'], interior=interior, Q={p.id: p.Q.copy() for p in sim.plates})


def rates(g, old, new):
    dst = np.flatnonzero(new['interior'])
    src = dst.copy()
    survive = np.zeros(len(dst), bool)
    for p in old['Q'].keys() & new['Q'].keys():
        sel = new['plate'][dst] == p
        if sel.any():
            xyz = (g.xyz[dst[sel]] @ new['Q'][p]) @ old['Q'][p].T
            src[sel] = nearest_nodes(g, xyz)
            survive |= sel
    row = {}
    for name, j in [('', dst), ('moving_', src)]:
        same = survive & old['interior'][j] & (old['plate'][j] == new['plate'][dst])
        a, b = j[same], dst[same]
        w = g.area[b]
        row[name+'area'] = float(w.sum()/1e12)
        w = w/w.sum()
        for key in ('air', 'random', 'other_air', 'other_random'):
            d = new[key][b].astype(float)-old[key][a]
            row[name+key] = float(np.sqrt(w@(d*d)))
        row[name+'change'] = wmedian(abs(new['z'][b]-old['z'][a]), w)
        for key in ('z', 'marine'):
            row[name+key+'_flip'] = float(100*(w@((new[key][b] > 0) != (old[key][a] > 0))))
    return row


def replay(seed, rule):
    if rule not in ('control', 'arc'):
        raise ValueError(rule)
    rows = []
    old = None

    def observe(sim, hosts, state):
        nonlocal old
        g = sim.g
        volume = np.maximum(-sim._surface[1], 0.)@g.area/1e9
        np.testing.assert_allclose(volume, sim.p['water_volume_km3'], rtol=1.e-7)
        now = sample(sim, state)
        row = dict(t=sim.t, sea=float(sim.sea_level), peak=float(now['z'].max()))
        if old is not None:
            row.update(rates(g, old, now))
        if sim.t % 5 == 0:
            for key in ('z', 'marine'):
                metrics = Geo(g).measures(now[key].astype(float))
                for k in ('land', 'lowflat4', 'low_far300', 'crossings', 'far300'):
                    row[key+'_'+k] = metrics[k]
                if seed == 'earth' and sim.t == 0:
                    ref = references(g)
                    if key == 'marine':
                        ref = marine_surface(ref, g)[0]
                    for region, mask in boxes(*coords(g.xyz)).items():
                        q = mask & low(ref)
                        row[key+'_'+region] = float(g.area[q & (now[key] <= 0)].sum()/1e12)
        rows.append(row)
        old = now
        if sim.t % 10 == 0:
            print(seed, rule, sim.t, flush=True)

    if seed == 'earth':
        if rule == 'control':
            forced.verify(ROOT, 'forced', 40, restart_folder=OUT/'51', observe=observe)
        else:
            sim, hosts = forced.resume(ROOT, 40, OUT/'51')
            sim.mantle.p['residual_time'] = rule
            observe(sim, hosts, sim.state())
            for t in range(40, 0, -1):
                hosts, _ = forced.drive(sim, hosts, ROOT/'stages', t)
                observe(sim, hosts, sim.state())
    else:
        source = Path(json.loads((CACHE/'verified.json').read_text())['source'])
        src = source/f'seed{seed}'/'snapshots'
        path = CACHE/f'seed{seed}.npz'
        if digest(path) != json.loads(path.with_suffix('.json').read_text())['sha256']:
            raise ValueError('Changed checkpoint')
        # This cache predates the pass 206 default. Preserve its original forcing.
        sim = PlateSim(CubeSphere(217), seed=seed, params={'threads': 2, 'residual_time': 'ease'})
        if json.loads(json.dumps(sim.p)) != json.loads(json.dumps(run_params(src.parent))):
            raise ValueError('Expected the original development arm')
        _read(path, 217, seed, 2, 1, sim)
        assert sim.t == -40.
        for i in range(41):
            if i:
                sim.step()
            st = sim.state()
            if not i or (rule == 'control' and i % 5 == 0):
                with np.load(src/f't{sim.t:+07.1f}.npz') as saved:
                    check(saved, st, seed)
            if not i and rule != 'control':
                sim.mantle.p['residual_time'] = rule
            observe(sim, None, st)
    (DEST/f'{seed}-{rule}.json').write_text(json.dumps(rows, allow_nan=False))


if __name__ == '__main__':
    DEST.mkdir(exist_ok=True)
    with ProcessPoolExecutor(7) as pool:
        seeds = DEVELOPMENT if 'generated' in sys.argv else (*DEVELOPMENT, 'earth')
        jobs = [pool.submit(replay, seed, sys.argv[1]) for seed in seeds]
        for job in jobs:
            job.result()
