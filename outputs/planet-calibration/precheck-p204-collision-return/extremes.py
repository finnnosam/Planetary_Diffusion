"""Reconcile the two deciding material-site deposits on the unchanged control branch."""
from pathlib import Path
import json
import sys
from unittest.mock import patch

import numpy as np

import placement
from audit import BASE, HERE, branch, check


def trace(cache):
    seed = 1002
    sim = branch(cache, seed)
    archive = BASE/f'seed{seed}/snapshots'
    reference = json.loads((HERE/f'events-{seed}.json').read_text())
    targets = {19: (21, 102355, 'surviving'), 7: (0, 158094, 'nearest')}
    assert all(reference[39-age]['age'] == age for age in targets)
    original = placement.record
    found = []

    def event(s, k, pl, ws, cs, f, v):
        result = original(s, k, pl, ws, cs, f, v)
        t = int(-s.t)
        pid, node, mode = targets[t]
        if pl.id != pid:
            return result
        stats, sites, lost = result
        assert stats[mode]['node'] == node
        nearest = s._claim_idx[k, ws] == node
        overlap = np.sum(np.where(cs == node, f, 0.), axis=1)
        keep = ~lost[np.searchsorted(sites, cs)]
        denom = np.sum(np.where(keep, f, 0.), axis=1)
        survives = not lost[np.searchsorted(sites, node)]
        live = np.where(denom > 0., overlap*survives/np.maximum(denom, 1.e-12), nearest)
        a = s.g.area[node]
        print(t, 'Ma, plate', pid, 'site', node, 'area', a/1.e6, 'survives', survives)
        for i in np.flatnonzero(nearest | (overlap > 0.)):
            print('world', ws[i], 'area km²', s.g.area[ws[i]]/1.e6, 'km³', v[i]/1.e9,
                  'shares in order', float(nearest[i]), overlap[i], live[i],
                  'world gain m', v[i]/s.g.area[ws[i]])
        h = np.asarray([v@w/a for w in (nearest.astype(float), overlap, live)])
        print('summed additions in m', h, flush=True)
        for kind, measure in zip(placement.KINDS, h, strict=True):
            if stats[kind]['node'] == node:
                np.testing.assert_allclose(measure, stats[kind]['peak'], rtol=1.e-10, atol=0.)
        found.append(t)
        return result

    for age in range(40, 4, -1):
        if age in targets:
            logs = []
            with patch.object(placement, 'record', event), patch.object(
                    sim, '_update_rasters', lambda *args, **kw: placement.inspect(sim, logs, *args, **kw)):
                sim.step()
            assert json.loads(json.dumps(logs[0], default=int)) == reference[39-age]
        elif age != 40:
            sim.step()
        assert sim.t == -age
        if age % 5 == 0:
            with np.load(archive/f't{sim.t:+07.1f}.npz') as saved:
                check(saved, sim.state(), seed)
    assert found == list(targets)
    print('Both event records and eight saves matched')


if __name__ == '__main__':
    trace(Path(sys.argv[1]))
