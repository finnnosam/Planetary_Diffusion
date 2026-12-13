"""Test complete search against the old nearest-site matching on identical donor batches."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_grid.fields import nearest_nodes
from scripts import earth_forced as d


def legacy(g, src, dst, donors, target, world):
    # Recreate the former allocation on a private mask, without moving any columns.
    xyz = g.xyz[donors]@src.Q.T@dst.Q
    near = nearest_nodes(g, xyz)
    sites = np.column_stack((near, g.nbr[near]))
    dist = np.sum((g.xyz[sites]-xyz[:, None])**2, axis=2)
    available = (sites >= 0) & ~dst.mask[sites] & (target[world[sites]] == dst.id)
    dist[~available] = np.inf
    taken = np.zeros(g.size, bool)
    winner = np.full(len(donors), -1)
    for col in np.argsort(dist, axis=1).T:
        idx = np.arange(len(col))
        js = sites[idx, col]
        cost = dist[idx, col]
        ok = (winner < 0) & ~taken[js] & np.isfinite(cost)
        if not ok.any():
            break
        order = np.flatnonzero(ok)[np.argsort(cost[ok], kind='stable')]
        _, first = np.unique(js[order], return_index=True)
        win = order[first]
        winner[win] = js[win]
        taken[js[win]] = True
    return sites, available, winner


def run(root, folder):
    move, transfer = d.change_host, d.transfer
    tallies = []

    def tracked(sim, hosts, labels, vectors):
        row = dict(age=int(-sim.t), attempts=0, moved=0, extra=0, area=0., continental=0.,
                   relative_error=0., crust_error=0., sediment_error=0.)
        tallies.append(row)
        v, s = sim.continental_volume(), sim.continental_sediment_volume()
        result = transfer(sim, hosts, labels, vectors)
        row['crust_error'] = abs(result[1]['crust_delta_km3']*1e9/v)
        row['sediment_error'] = abs(result[1]['sediment_delta_km3']*1e9/s)
        return result

    def observe(g, src, dst, donors, target, world, **options):
        row = tallies[-1]
        sites, available, old = legacy(g, src, dst, donors, target, world)
        occupied = dst.mask.copy()
        cont = src.cont[donors]
        volume = move(g, src, dst, donors, target, world, **options)
        moved = ~src.mask[donors]
        new = np.flatnonzero(dst.mask & ~occupied)
        assert len(new) == moved.sum() and np.all(target[world[new]] == dst.id)
        assert np.all(moved[old >= 0]) and dst.mask[old[old >= 0]].all()
        assert not (available[~moved] & ~dst.mask[sites[~moved]]).any()
        assert abs(volume-g.area[donors[moved]].sum()) <= 1e-10*max(volume, 1.)
        extra = moved & (old < 0)
        row['attempts'] += len(donors)
        row['moved'] += len(new)
        row['extra'] += int(extra.sum())
        row['area'] += g.area[donors[extra]].sum()/1e6
        row['continental'] += g.area[donors[extra & cont]].sum()/1e6
        if len(new):
            for key in d.COLUMNS:
                before = np.sum(getattr(src, key)[donors[moved]]*g.area[donors[moved]])
                after = np.sum(getattr(dst, key)[new]*g.area[new])
                err = abs(before-after)/max(1., abs(before))
                assert err < 1e-6, (key, before, after)
                row['relative_error'] = max(row['relative_error'], err)
        return volume

    with patch.object(d, 'change_host', observe), patch.object(d, 'transfer', tracked):
        d.run(root, folder, checkpoints=[240, 180, 130, 85, 51, 40, 20, 10, 1])
    (root/folder/'allocations.json').write_text(json.dumps(tallies, allow_nan=False))


if __name__ == '__main__':
    run(Path(sys.argv[1]), sys.argv[2])
