"""Trace the material maxima, with and without redistributing the incoming area."""
import json
from pathlib import Path
from unittest.mock import patch
import sys

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import components, nearest_label
from planet_tectonics.plates import PlateSim

import events
from events import direct


def path(root, folder, mode, age, stop, expected):
    original = events.remap
    previous = PlateSim._carry_hidden
    cache = {}

    def prepare(sim, small, k, j, big, sh, active):
        g = sim.g
        before = np.where(big.mask & big.cont, big.thick, 0.)
        old = sh['thick'].copy()
        answer = original(sim, small, k, j, big, sh, active)
        if not answer:
            return answer
        read = small.cont[j]
        k, j = k[read], j[read]
        cap = np.bincount(j, weights=g.area[k], minlength=g.size)
        targets = (big.mask & big.cont).copy()
        targets[k] = True
        groups = components(targets, g.nbr)
        donors = (sim.owner[sim._forward_nodes(small)] == small.id) & small.mask & small.cont
        own = np.flatnonzero(donors & (cap == 0))
        supply = np.where(cap > 0, g.area, 0.)
        if own.size:
            near, _ = nearest_label(np.where(cap > 0, np.arange(g.size), -1), g.nbr, g.dist)
            np.add.at(supply, near[own], g.area[own])
        incoming = np.zeros(g.size)
        incoming[k] = sh['thick'][j]
        cache[small.id] = big, before, incoming, targets
        if (int(-sim.t), small.id) in [(130, 0), (130, 20), (84, 66), (51, 89)]:
            max_site = old[j].argmax()
            site, source = k[max_site], j[max_site]
            group = groups[site]
            sites = groups == group
            share = sites[k]
            total = np.sum(g.area[k[share]]*(supply/cap.clip(min=1.))[j[share]])
            print('receiver', int(-sim.t), mode, small.id, big.id, int(site), int(source),
                  'sites, ratio, component ratio, old and new', sites.sum(), supply[source]/cap[source],
                  total/g.area[sites].sum(), old[source], sh['thick'][source], flush=True)
        return answer

    def trace(sim, small):
        if small.id not in cache:
            return previous(sim, small)
        big, before, incoming, targets = cache.pop(small.id)
        thick = np.where(big.cont & big.mask, big.thick, 0.)
        previous(sim, small)
        k = int(np.argmax(np.where(big.cont & big.mask, big.thick, 0.)))
        if big.thick[k] < 120000.:
            return
        owners = sim.owner[sim._forward_nodes(small)]
        hidden = np.flatnonzero(small.mask & small.cont & ~sim._merge_read & (owners == big.id))
        loc = nearest_nodes(sim.g, (sim.g.xyz[hidden]@small.Q.T)@big.Q)
        src = hidden[loc == k]
        print('peak', int(-sim.t), mode, small.id, big.id, k,
              'start, direct, original footprint, before hidden, after hidden', before[k], incoming[k],
              targets[k], thick[k], big.thick[k], 'hidden', src.tolist(), small.thick[src].tolist(), flush=True)

    with patch.object(events, 'remap', prepare), patch.object(PlateSim, '_carry_hidden', trace):
        steps, records = events.path(root, folder, age, stop, mode)
    assert not cache and steps == expected['steps'] and records == expected['records']
    print('reproduced', mode, age, flush=True)


if __name__ == '__main__':
    results = json.loads(Path(__file__).with_name('selected.json').read_text())
    for i, (a, b) in enumerate(direct.CASES):
        for mode in ('original', 'capacity'):
            path(Path(sys.argv[1]), sys.argv[2], mode, a, b, results[mode][i])
