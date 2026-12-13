"""Test whether the local lake calculation creates the free-motion Earth warning on identical inputs."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scripts import earth_forced, plate_checkpoint
from scripts.earth_drift import snapshot
from scripts.earth_replay import restored
from scripts.plate_origins import FIELDS, monitor, erosion_peak


def resume(root, folder, age):
    sim, _ = restored(root, {'lake_fill_rule': 'coupled'}, False)
    prior = ()
    if sim.p.get('backarc_strip') == 'any' and 'backarc_strip' not in json.loads(
            (root/'initial.json').read_text()).get('params_effective', {}):
        prior = ({k: v for k, v in sim.p.items() if k != 'backarc_strip'},)
    plate_checkpoint._read(root/folder/f'restart-{age:03}.npz', 217, sim.seed, 2, earth_forced._identity(root), sim,
                           prior_params=prior)
    sim.p.setdefault('backarc_strip', 'any')
    assert sim.t == -age
    return sim


def run(root, folder, start):
    info = json.loads((root/'historical/seed0/history.json').read_text())
    reference = resume(root, folder, 1)
    expected = reference.state()
    peak = int(expected['elevation_m'].argmax())
    del reference
    for rule in ('coupled', 'exact'):
        sim = resume(root, folder, start)
        sim.p['lake_fill_rule'] = rule
        initial = sim.state()['elevation_m'][peak]
        record = {}
        erode = sim._erode

        def surface(th):
            w = sim.world
            owner = sim.owner[peak]
            details = []
            for k, (ws, cs, wt) in sim._tent.items():
                for n in np.flatnonzero(ws == peak):
                    p = sim.plates[k]
                    for j in np.unique(cs[n, wt[n] > 0]):
                        details.append((p.id, int(j), round(float(wt[n, cs[n] == j].sum()), 4),
                                        round(float(p.thick[j]), 3), round(float(p.sed[j]), 3)))
            a, b = erode(th)
            record.update(plate=int(owner), inputs=details, pre_z=float(sim.z_last[peak]),
                          assembled=float(w['thick'][peak]), th=float(th[peak]), sed=float(w['sed'][peak]),
                          cut=float(a[peak]), ds=float(b[peak]))
            return a, b

        for _ in range(start):
            with patch.object(sim, '_erode', surface):
                sim.step()
            st = sim.state()
            z = st['elevation_m']
            row = dict(**monitor(sim, st), **erosion_peak(sim, st))
            if rule == 'coupled':
                assert row == info['series'][250+int(sim.t)]
                if sim.t == -1.:
                    for k in st:
                        np.testing.assert_array_equal(st[k], expected[k], err_msg=k)
                if sim.t % 5 == 0:
                    with np.load(snapshot(root/'historical', 0, int(-sim.t))) as a:
                        for k in FIELDS:
                            np.testing.assert_array_equal(st[k], a[k])
            print('departure, rule, time', start, rule, int(sim.t), 'peak and count', float(z.max()), int((z > 8850).sum()),
                  'node', peak, float(initial), float(z[peak]), record, flush=True)
            initial = z[peak]


if __name__ == '__main__':
    for start in (2, 10):
        run(Path(sys.argv[1]), sys.argv[2], start)
