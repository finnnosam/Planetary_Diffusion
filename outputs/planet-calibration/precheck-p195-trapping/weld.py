"""Identify the sources of the material that supplies most of the 1 Ma high."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_tectonics import events
from scripts.plate_origins import monitor, erosion_peak
from high import SITE, resume, material


def trace(root, folder):
    sim = resume(root, folder, 10)
    series = json.loads((root/'historical/seed0/history.json').read_text())['series']
    g = sim.g
    shares, hidden, spread = sim._merge_shares, sim._carry_hidden, events.spread_columns

    def describe(small, ids):
        for i in ids:
            print('source id, k, area, crust, sed, rock', small.id, i, g.area[i]/1.e6,
                  small.thick[i], small.sed[i], small.rock[i])

    def exposed(small, k, j, free, big):
        sh, take = shares(small, k, j, free, big)
        print('transfer', sim.t, small.id, big.id, 'previous mask', big.mask[SITE], 'target km²', g.area[SITE]/1.e6)
        ix = np.flatnonzero(k == SITE)
        if ix.size:
            i = j[ix[0]]
            pulled = np.bincount(j, weights=g.area[k], minlength=g.size)
            own = (sim.owner[sim._forward_nodes(small)] == small.id) & small.mask
            lab = np.where((pulled > 0) & small.cont, np.arange(g.size), -1).astype(np.int64)
            near, _ = events.nearest_label(lab, g.nbr, g.dist)
            others = np.flatnonzero(own & small.cont & (pulled == 0) & (near == i))
            donors = np.r_[i, others]
            print('reading', i, 'continental', small.cont[i], 'new', take[ix], 'readers', k[j == i])
            print('area ratio', g.area[donors].sum()/pulled[i])
            describe(small, donors)
            for name in ('thick', 'sed', 'rock'):
                expected = (g.area[donors]*getattr(small, name)[donors]).sum()/pulled[i]
                print(name, 'per receiver', expected)
                if small.cont[i]:
                    np.testing.assert_allclose(expected, sh[name][i], rtol=1.e-12)
        return sh, take

    def seam(pl, dest, src, area):
        print('seam at site', src[dest == SITE], 'site used by', dest[src == SITE])
        return spread(pl, dest, src, area)

    def carry(small):
        big = next(pl for pl in sim.plates if pl.id == 13)
        own = sim.owner[sim._forward_nodes(small)]
        hid = np.flatnonzero(small.mask & small.cont & (own == big.id) & ~sim._merge_read)
        k = events.fields.nearest_nodes(g, (g.xyz[hid]@small.Q.T)@big.Q)
        print('hidden donors', hid[k == SITE])
        describe(small, hid[k == SITE])
        print('before carry', material(sim))
        hidden(small)
        print('after carry', material(sim))

    with ExitStack() as s:
        for parent, key, fn in [(sim, '_merge_shares', exposed), (sim, '_carry_hidden', carry),
                                (events, 'spread_columns', seam)]:
            s.enter_context(patch.object(parent, key, fn))
        for t in range(9, 0, -1):
            sim.step()
            st = sim.state()
            assert dict(**monitor(sim, st), **erosion_peak(sim, st)) == series[250-t]
            if t <= 2:
                ref = resume(root, folder, t).state()
                for field in ref:
                    np.testing.assert_array_equal(st[field], ref[field], err_msg=field)
                print('checked', t, 'Ma')


if __name__ == '__main__':
    trace(Path(sys.argv[1]), sys.argv[2])
