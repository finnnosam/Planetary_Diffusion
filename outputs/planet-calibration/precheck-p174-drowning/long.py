"""Pass 174. Paired long prescribed histories, using the same initializers as the early probe."""
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from residual import make
from scripts.earth_drift import AGES
from scripts.earth_forced import drive, prescribe, rotations
from scripts.earth_history import equirect_nodes, reduce_grid
from scripts.plate_origins import monitor, FIELDS
from earth_trace import original_return, ROOT, OUT

LONG = ROOT.parent/'earth-support-174'
PAIR = ('inherited','slabs')


@original_return()
def run(kind):
    folder = LONG/kind
    folder.mkdir()
    sim, meta, fit = make(kind)
    (folder/'initial.json').write_text(json.dumps(dict(**meta, fit=fit, residual=kind=='inherited')))
    idx = equirect_nodes(sim.g, 720)
    short = rotations(meta['initial_ids'])
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    a = sim.g.area
    with np.load(OUT/f'{kind}.npz') as reference, (folder/'history.jsonl').open('x') as f:
        for step in range(251):
            age = 250-step
            info = {}
            if 0 < step <= 10:
                expected = prescribe(sim, short[step-1])
                sim.step()
                np.testing.assert_allclose([p.Q for p in sim.plates], expected, atol=1e-8, rtol=0)
            elif step > 10:
                hosts, info = drive(sim, hosts, ROOT/'stages', age+1)
            state = sim.state()
            if step <= 40:
                np.testing.assert_array_equal(reduce_grid(state['elevation_m'][idx], 4), reference[str(age)])
            r = sim.mantle.flow.record
            np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1e-10)
            c = state['continental']
            z = state['elevation_m']
            row = dict(**monitor(sim,state), sea=float(state['sea_level_m']), **info,
                       wet_pct=100*a[c & (z <= 0)].sum()/a[c].sum(), deep_pct=100*a[c & (z < -500)].sum()/a.sum())
            print(json.dumps(row, allow_nan=False), file=f, flush=True)
            if age in AGES:
                np.savez_compressed(folder/f'{age:03d}.npz', **{k: state[k] for k in FIELDS},
                                    time_myr=-age, dyn=sim.dyn.astype('f'), sediment=state['sediment_m'])
                print(kind, age, round(row['wet_pct'],2), flush=True)


if __name__ == '__main__':
    LONG.mkdir(exist_ok=True)  # Each trajectory still requires a fresh folder.
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, PAIR))
