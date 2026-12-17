"""Full physical reruns from pass 211 input with pass 214 kinematic domains."""
import argparse
import json
from unittest.mock import patch
import numpy as np
from audit import ROOT, forced, digest
from scripts.earth_windows import water


def run(rule):
    root = ROOT/'physical'
    folder = rule+'-215-full'
    original = forced.monitor
    log = []

    def observe(sim, st):
        record = sim.mantle.flow.record
        w = water(sim)
        np.testing.assert_allclose(record.total_mass()+record.exited_kg, record.deposited_kg, rtol=1.e-10)
        supply = getattr(sim,'slab_supply',{})
        if supply:
            assert supply['matched'] == sum(supply.get(key,0) for key in
                                              ('last_free','first_hidden','while_hidden','at_removal'))
            assert supply['matched'] <= supply['removed']
        log.append(dict(age=int(-sim.t), water=w, deposited=record.deposited_kg, exited=record.exited_kg,
                        trenches=int(np.sum(getattr(sim,'trench',False))), hash=digest(st),
                        rms=np.sqrt(np.average(sim.mantle.flow.h_air**2,weights=sim.g.area)),
                        supply=supply))
        return original(sim, st)
    with patch.object(forced,'monitor',observe):
        forced.run(root, folder, checkpoints=(200, 85, 40, 6, 2), advect_domains=True, crossing_rule=rule,
                   weld_continents=True)
    (root/folder/'response.json').write_text(json.dumps(log, allow_nan=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('rule', choices=('material','burial'))
    run(parser.parse_args().rule)
