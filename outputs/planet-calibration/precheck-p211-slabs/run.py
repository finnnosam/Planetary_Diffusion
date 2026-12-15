"""Full prescribed runs from identical columns with a compact per-step response log."""
import argparse
import json
import shutil
from unittest.mock import patch

import numpy as np

from planet_grid.paths import OUTPUTS
from scripts import earth_forced as forced
from scripts.earth_windows import water, digest

OUT = OUTPUTS/'earth-response-211'
START = OUTPUTS/'earth-start-209'
STAGES = OUTPUTS/'earth-start-206-arc/stages'


def prepare(mode):
    root = OUT/mode
    root.mkdir(exist_ok=False, parents=True)
    for name in ('initial.npz', 'relief.npz'):
        shutil.copyfile(START/name, root/name)
    info = json.loads((START/'initial.json').read_text())
    if mode != 'measured':
        info['changes'] = dict(flow_power=mode)
        info['params_effective'].update(info['changes'])
    (root/'initial.json').write_text(json.dumps(info))
    shutil.copytree(STAGES, root/'stages')
    return root


def run(mode):
    root = prepare(mode)
    monitor = forced.monitor
    with (root/'response.jsonl').open('x') as log:
        def observe(sim, state):
            flow = sim.mantle.flow
            r = flow.record
            np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1.e-10)
            row = dict(age=int(-sim.t), hash=digest(state), water=water(sim),
                       rms=np.sqrt(np.average(flow.h_air**2, weights=sim.g.area)),
                       raw_rms=np.sqrt(flow.raw_power.sum()/(4*np.pi)),
                       deposited=r.deposited_kg, exited=r.exited_kg, deep=r.mass[r.z >= flow.z_cut].sum(),
                       supply=getattr(sim, 'slab_supply', {}))
            print(json.dumps(row, allow_nan=False), file=log, flush=True)
            return monitor(sim, state)

        with patch.object(forced, 'monitor', observe):
            forced.run(root, 'forced', checkpoints=(200, 40, 2) if mode == 'physical' else (2,))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['measured', 'bounded', 'physical'])
    run(parser.parse_args().mode)
