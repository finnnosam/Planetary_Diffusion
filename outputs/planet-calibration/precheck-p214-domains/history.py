"""Replay pass 211 from the original inputs. Only write to a fresh sibling folder."""
import argparse
import json
from unittest.mock import patch

import numpy as np

from branch import ROOT, forced, water, digest


def run(mode, folder):
    root = ROOT/mode
    original = forced.monitor
    log = []
    def observe(sim, st):
        record = sim.mantle.flow.record
        np.testing.assert_allclose(water(sim), sim.p['water_volume_km3'], rtol=1.e-7)
        np.testing.assert_allclose(record.total_mass()+record.exited_kg, record.deposited_kg, rtol=1.e-10)
        log.append(dict(age=int(-sim.t), deposited=record.deposited_kg, trenches=int(np.sum(getattr(sim, 'trench', False))),
                        hash=digest(st), rms=np.sqrt(np.average(sim.mantle.flow.h_air**2,weights=sim.g.area)),
                        supply=getattr(sim,'slab_supply',{})))
        return original(sim, st)
    with patch.object(forced, 'monitor', observe):
        forced.run(root, folder, checkpoints=(200, 40, 2), advect_domains=True, crossing_rule='domain',
                   weld_continents=True)
    (root/folder/'response.json').write_text(json.dumps(log,allow_nan=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=('measured', 'physical'))
    parser.add_argument('--folder', default='contacts-214')
    args = parser.parse_args()
    run(args.mode, args.folder)
