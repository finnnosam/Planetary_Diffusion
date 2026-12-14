"""Counterfactuals on an independently verified Earth Motion restart."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from unittest.mock import patch

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_landscape import graph_landscape as gl
from scripts.earth_event_atlas import coords, main_water
from scripts.earth_event_replay import OUT, ROOT, forced, observe


# Checkpoint folder, last simulated age, last modified arrival, diagnostics.
EVENTS = {
    240: (ROOT/'forced', 205, 205, {'initial'}),
    200: (OUT/'240', 0, 199, {'parent', 'retain'}),
    170: (OUT/'240', 0, 145, {'701'}),
    130: (ROOT/'forced', 0, 85, {'801'}),
    85: (ROOT/'forced', 0, 0, {'network'}),
    30: (OUT/'51', 0, 0, {'network'}),
    40: (OUT/'51', 0, 0, {'time', 'pulse', '801', '201', 'outlets'}),
}


def check(age):
    source, end, _, _ = EVENTS[age]
    if age != 40:
        from scripts.earth_event_replay import SEGMENTS
        from scripts.earth_event_paths import history
        for a, b in SEGMENTS:
            if json.loads((OUT/str(a)/'verified.json').read_text()) != [a, b, forced._identity(ROOT)]:
                raise ValueError('Missing full control')

        def compare(sim, hosts, state):
            with np.load(history(int(-sim.t))) as d:
                for k in state.keys() & set(d.files):
                    np.testing.assert_array_equal(state[k], d[k])

        forced.verify(ROOT, 'forced', age, age-1, restart_folder=source, observe=compare)
    else:
        forced.verify(ROOT, 'forced', age, end, restart_folder=source)
    (OUT/f'check{age}.json').write_text(json.dumps([age, end, forced._identity(ROOT)]))


def restrict_outlets(step):
    """Filter the shared seed array once. Shelf work reads the same mask."""
    first = True

    def apply(g, z, seed, *args, **kwargs):
        nonlocal first
        if first:
            first = False
            seed &= main_water(z, g)
        return step(g, z, seed, *args, **kwargs)

    return apply


def network_step(sim, hosts, t):
    """Isolate transfers driven by the nearest-rigid fallback in the India–Asia network."""
    stages = ROOT/'stages'
    with np.load(stages/f'{t:03}.npz') as d:
        nodes = d['network']
    x, y = coords(sim.g.xyz[nodes])
    nodes = nodes[(65 <= x) & (x < 105) & (0 <= y) & (y < 45)]
    labels, vectors, stats = forced.load_stage(stages, t, sim.g)
    before = labels[nodes].copy()
    for k, p in hosts.items():
        if k in vectors:
            labels[nodes[sim.owner[nodes] == p.id]] = k
    stats['retained_network_km2'] = sim.g.area[nodes[labels[nodes] != before]].sum()/1e6
    with patch.object(forced, 'load_stage', return_value=(labels, vectors, stats)):
        return forced.drive(sim, hosts, stages, t)


def experiment(age, mode):
    source, end, stop, modes = EVENTS[age]
    if mode not in modes:
        raise ValueError(f'Unexpected mode for {age}')
    if json.loads((OUT/f'check{age}.json').read_text()) != [age, end, forced._identity(ROOT)]:
        raise ValueError('Verify departure first')
    sim, hosts = forced.resume(ROOT, age, source)
    folder = OUT/f'{mode}-{age}'
    folder.mkdir(exist_ok=False)
    m = sim.mantle
    original = m._knots_at
    fixed = original(m.unplaced, -age)
    plate = hosts[int(mode)] if mode.isdigit() else None
    if plate is not None:
        rotation = plate.Q.copy()

    def replacement(knots, t):
        if knots is not m.unplaced or t > -stop or (mode == 'pulse' and t > -20):
            return original(knots, t)
        if plate is None:
            return fixed
        # step() has already rotated the material into the arrival frame.
        if not any(p is plate for p in sim.plates):
            raise ValueError('Carrier retired')
        return fixed[nearest_nodes(sim.g, (sim.g.xyz@plate.Q)@rotation.T)]

    if mode == 'initial':
        air = m.air

        def background(t):
            f = np.clip((t-m.t0)/sim.p['dt_knot_myr'], 0., 1.)
            return np.sin(.5*np.pi*f*f*(3-2*f))*m.flow.h_air

        initial = air(-age)-background(-age)
        m.air = lambda t: initial+background(t)
    elif plate is not None or mode in ('time', 'pulse'):
        m._knots_at = replacement
    log = (ROOT/'forced/history.jsonl').read_text().splitlines()
    observe(sim, hosts, sim.state(), folder)
    with (folder/'history.jsonl').open('x') as out:
        for t in range(age, end, -1):
            sim.parent_frame = {'parent': 'weld', 'retain': 'retain'}.get(mode) if t == age else None
            if mode == 'network':
                hosts, stats = network_step(sim, hosts, t)
            elif mode == 'outlets' and t == age:
                with patch.object(gl, 'surface_step', restrict_outlets(gl.surface_step)):
                    hosts, stats = forced.drive(sim, hosts, ROOT/'stages', t)
            else:
                hosts, stats = forced.drive(sim, hosts, ROOT/'stages', t)
            state = sim.state()
            expected = json.loads(log[251-t])
            for k in ['created', 'reference_plates', 'network_pct', 'network_error_km_myr']:
                if stats[k] != expected[k]:
                    raise ValueError(f'Changed reconstruction at {t} Ma')
            water = np.maximum(-sim._surface[1], 0.)@sim.g.area/1e9
            np.testing.assert_allclose(water, sim.p['water_volume_km3'], rtol=1.e-7)
            row = dict(**forced.monitor(sim, state), **stats, water_km3=water, sea=sim.sea_level,
                       crust_km3=sim.continental_volume()/1e9, solid_km3=sim.continental_sediment_volume()/1e9)
            print(json.dumps(row, allow_nan=False), file=out, flush=True)
            observe(sim, hosts, state, folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('age', type=int, choices=EVENTS)
    parser.add_argument('modes', choices=sorted({'check'}.union(*(v[-1] for v in EVENTS.values()))), nargs='+')
    args = parser.parse_args()
    if 'check' in args.modes:
        check(args.age)
    with ProcessPoolExecutor(4) as pool:
        jobs = [pool.submit(experiment, args.age, mode) for mode in args.modes if mode != 'check']
        for job in jobs:
            job.result()
