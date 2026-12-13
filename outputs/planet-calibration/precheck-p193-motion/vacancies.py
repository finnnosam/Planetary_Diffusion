"""Reproduce a contested change of host and measure it on read-only historical replays."""
import argparse
import inspect
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plate import Plate
from scripts import earth_forced as driver


def synthetic():
    g = CubeSphere(16)
    a, b = (Plate(i, g.size, [0, 0, 1], 0) for i in [2, 5])
    a.Q = rotation([1, 2, -3], .321)
    js = np.array([2, 3, 4])
    a.mask[js] = True
    a.thick[js] = [1, 2, 3]
    xyz = g.xyz[js]@a.Q.T
    near = nearest_nodes(g, xyz)
    sites = np.column_stack([near, g.nbr[near]])
    dist = np.sum((xyz[:, None]-g.xyz[sites])**2, 2)
    dist[sites < 0] = np.inf
    print('choices', np.take_along_axis(sites, dist.argsort(1), axis=1)[:, :3])
    opts = {'complete_search': False} if 'complete_search' in inspect.signature(driver.change_host).parameters else {}
    driver.change_host(g, a, b, js, np.full(g.size, b.id), np.arange(g.size), **opts)
    np.testing.assert_array_equal(np.flatnonzero(a.mask), [3])
    print('left', np.flatnonzero(a.mask), 'taken', np.flatnonzero(b.mask))


def measure(root, age, steps, folder='forced'):
    # Replay recorded states, instrumenting only the change_host return.
    original, transfer = driver.change_host, driver.transfer
    rows = []

    def observe(g, src, dst, donors, target, world, **options):
        moved = original(g, src, dst, donors, target, world, **options)
        old = donors[src.mask[donors]]
        row = rows[-1]
        row['attempts'] += len(donors)
        row['unmoved'] += len(old)
        row['moved_km2'] += moved/1e6
        if len(old):
            near = nearest_nodes(g, g.xyz[old]@src.Q.T@dst.Q)
            sites = np.column_stack([near, g.nbr[near]])
            eligible = (sites >= 0) & ~dst.mask[sites] & (target[world[sites]] == dst.id)
            ok = eligible.any(axis=1)
            row['missed'] += int(ok.sum())
            row['missed_km2'] += g.area[old[ok]].sum()/1e6
            row['continental_km2'] += g.area[old[ok & src.cont[old]]].sum()/1e6
            if ok.any():
                pending.append((src, old[ok], dst, sites[ok], eligible[ok]))
        return moved

    def tracked(sim, hosts, labels, vectors):
        pending.clear()
        rows.append(dict(age=int(-sim.t), attempts=0, unmoved=0, moved_km2=0., missed=0, missed_km2=0.,
                         continental_km2=0., still_open=0, still_open_km2=0.))
        ret = transfer(sim, hosts, labels, vectors)
        for src, old, dst, sites, eligible in pending:
            remains = src.mask[old] & (eligible & ~dst.mask[sites]).any(axis=1)
            rows[-1]['still_open'] += int(remains.sum())
            rows[-1]['still_open_km2'] += sim.g.area[old[remains]].sum()/1e6
        return ret

    pending = []
    with patch.object(driver, 'change_host', observe), patch.object(driver, 'transfer', tracked):
        driver.verify(root, folder, age, age-steps)
    print('totals', {k: round(sum(row[k] for row in rows), 4) for k in rows[0] if k != 'age'})
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path, nargs='?')
    parser.add_argument('age', type=int, nargs='?')
    parser.add_argument('steps', type=int, nargs='?', default=10)
    parser.add_argument('--folder', default='forced')
    a = parser.parse_args()
    if a.root:
        rows = measure(a.root, a.age, a.steps, a.folder)
        Path(__file__).with_name(f'vacancies-{a.age}.json').write_text(json.dumps(rows, allow_nan=False))
    else:
        synthetic()
