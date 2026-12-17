"""Use the same restart, loss observer and matched reference sites as pass 242."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p242-continuity'))
import run242
import compare242
from control242 import OUT as PREVIOUS, FULL, ROOT, restore, win
from scripts.historical_start import historical
from scripts.earth_relief import restore as restore_surface
from scripts.earth_motion import motion_parameters
from check243 import watch

OUT = PREVIOUS.parent/'earth-local-243'


def restart(age, folder):
    s, hosts, short = restore(age, folder if age == 42 else PREVIOUS/'control')
    s.p['claim_rule'] = 'local'
    return s, hosts, short


def prescribed(name):
    # Do not publish modified checkpoints as continuations of the old driver.
    with patch.multiple(run242, OUT=OUT, restore=restart), patch.object(run242.forced, 'save_checkpoint'):
        if name == 'cohort':
            run242.run(42, 0, 'raster', name, origin='cohort')
            compare242.cohorts(compare242.CubeSphere(217), OUT/name)
            return
        for start, end in [(66, 60), (240, 228), (42, 0)]:
            run242.run(start, end, 'raster', name)


def free(rule, label=None):
    changes = motion_parameters(None)
    changes['claim_rule'] = rule
    s, _ = historical(ROOT/'initial.npz', 0, changes)
    restore_surface(ROOT, s)
    initial = win.digest(s.state())
    print(initial, flush=True)
    path = OUT/f'free-{label or rule}'
    path.mkdir(exist_ok=True, parents=True)
    rows = []
    for k in range(251):
        if k:
            s.step()
        state = s.state()
        row = watch(s, state)
        row.update(area=s.g.area[s.world['cont']].sum()/1e12, volume=s.continental_volume()/1e9,
                   digest=win.digest(state))
        if k:
            row.update(s.slab_supply)
        rows.append(row)
        if k % 10 == 0 or (k >= 210 and k % 5 == 0):
            print(rule, k, row['peak'], row['sea'], row['slab'], flush=True)
            np.savez_compressed(path/f'surface-{250-k}.npz', raw=s._surface[1],
                                H=s.mantle.flow.H, cont=s.world['cont'])
            compare242.save(path/'history.csv', [{j: r.get(j) for j in rows[-1]} for r in rows])


if __name__ == '__main__':
    if sys.argv[1] == 'prescribed':
        prescribed(sys.argv[2])
    elif sys.argv[1] == 'initial':
        from planet_tectonics.contacts import LocalContacts, ContactStep
        with patch.object(LocalContacts, 'retain', ContactStep.retain):
            free('local', 'local')
    else:
        free(*sys.argv[1:])
