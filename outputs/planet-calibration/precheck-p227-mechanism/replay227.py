"""Run the original branch and vary the treatment of water from the same 42 Ma state."""
from pathlib import Path
import sys
import time
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'precheck-p224-lowering'))
from record224 import OLD, ROOT, RUN, forced, win, OUTPUTS, OUT as ORIGINAL

OUT = OUTPUTS / 'earth-mechanism-227'
DATES = (40, 35, 30, 25, 20, 15, 10, 0)


def run(arm):
    start = time.monotonic()
    control = arm == 'control'
    if not control and arm != 'continuous':
        raise ValueError(arm)
    folder = OUT / arm
    folder.mkdir(exist_ok=True, parents=True)
    age = 85 if control else 42
    sim, hosts = forced.resume(ROOT, age, RUN if control else OUT)
    if control:
        sim.network_rule = forced.DEFAULT_NETWORK_RULE
    assert sim.network_rule == 'persist' and sim.p['mantle_water_rule'] == 'lagged'
    if not control:
        sim.p['mantle_water_rule'] = 'continuous'
    keys = np.load(ORIGINAL/'points.npz')['key']
    for t in range(age - 1, -1, -1):
        hosts, _ = forced.drive(sim, hosts, ROOT / 'stages', t+1)
        win.water(sim)
        z, sea = sim._surface[1], sim.sea_level
        with np.load(OLD / f'persist/{t:03}.npz') as f:
            current = win.keys(sim)
            expected = f['live'].cumsum()
            if control:
                np.testing.assert_array_equal(current, expected)
            missing = np.setdiff1d(expected,current,assume_unique=True)
            added = np.setdiff1d(current,expected,assume_unique=True)
            alive = np.isin(keys[t],current)
            np.testing.assert_array_equal([p.Q for p in sorted(sim.plates,key=lambda p:p.id)], f['Q'])
        with np.load(ORIGINAL / f'sample/{t:03}.npz') as d:
            nodes = d['nodes']
            if control:
                np.testing.assert_allclose(z[nodes]+sea, d['ground'], atol=1e-7, rtol=0)
            if t <= 42:
                idx = sim._claim_idx[sim.owner_slot[nodes],nodes]
                key = sim.material_owner[nodes]*sim.g.size+idx
                key = np.where(sim.new_crust[nodes],-1,key)
                if control:
                    np.testing.assert_array_equal(key, d['reader'])
                flow = sim.mantle.flow
                np.savez_compressed(folder / f'{t:03}.npz', ground=z[nodes]+sea, sea=sea,
                                    air=flow.h_air[nodes], reader=key, sed=sim.world['sed'][nodes],
                                    thick=sim.world['thick'][nodes], alive=alive,
                                    missing=missing.size, added=added.size)
                if control and t in DATES:
                    r = flow.record
                    k = r.z >= flow.z_cut
                    np.savez_compressed(OUT / f'load-{t:03}.npz', pos=r.pos[k], mass=r.mass[k],
                                        z=r.z[k], born=r.born[k], H=flow.H)
        if control and t == 42:
            forced.save_checkpoint(ROOT, OUT, sim, hosts)
        if t % 5 == 0 or t == 42:
            print(arm, t, round(time.monotonic()-start,1), flush=True)


if __name__ == '__main__':
    run(sys.argv[1])
