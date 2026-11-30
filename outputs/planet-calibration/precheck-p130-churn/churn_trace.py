r"""Pass 130 (journal 183): replay one development seed on today's default to -40 Myr (checked against the sweep's
snapshots), then run the last 40 steps with frozen plates under one arm, and save the 0 Myr elevation. Run from the
repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p130-churn\churn_trace.py --seed 1001 --arm F0

Arms: F0 frozen, today's default; F1 frozen, erosion off; F2 frozen, sediment_entrainment 'bedrock' (with sediment_rock 'none', which 'burial' requires to be 'cover'); F3 frozen,
thickening_local_isostasy True. Plates are frozen as in Astra's p9f: every plate's speed set to zero after each motion
update. Reported per frozen step: the median |elevation change| on continental nodes within 200 m of sea level."""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim

HERE = Path(__file__).resolve().parent
REF = Path('outputs/planet-calibration/sweep-20261129-132032/isolated_hidden-keep')
ARMS = {'F0': {}, 'F1': {'erosion': False}, 'F2': {'sediment_entrainment': 'bedrock', 'sediment_rock': 'none'},
        'F3': {'thickening_local_isostasy': True}}


class Probe(PlateSim):
    freeze = False

    def _update_motion(self):
        super()._update_motion()
        if self.freeze:
            for pl in self.plates:
                pl.speed = 0.


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--arm', choices=list(ARMS), required=True)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    a_ = ap.parse_args()
    a_.out.mkdir(parents=True, exist_ok=True)
    g = CubeSphere(217)
    sim = Probe(g, seed=a_.seed, t0=-250., params={'threads': 2.0})
    sim.state()
    ident = {}
    churn = []
    z_prev = None
    for s in range(250):
        if s == 210:
            sim.freeze = True
            for pl in sim.plates:
                pl.speed = 0.
            sim.p.update(ARMS[a_.arm])
        sim.step()
        st = sim.state()
        t = int(round(sim.t))
        if s < 210 and t % 10 == 0:
            ref = REF/f'seed{a_.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
            if ref.exists():
                ident[t] = bool(np.array_equal(np.load(ref)['elevation_m'], st['elevation_m']))
        z = st['elevation_m'].astype(np.float64)
        if s >= 210 and z_prev is not None:
            m = sim.world['cont'] & (np.abs(z_prev) < 200)
            churn.append(float(np.median(np.abs(z-z_prev)[m])))
        if s >= 209:
            z_prev = z
    np.savez_compressed(a_.out/f'z_{a_.seed}_{a_.arm}.npz', elevation_m=st['elevation_m'], time_myr=sim.t)
    out = {'seed': a_.seed, 'arm': a_.arm, 'identical_to_sweep_before_freeze': ident, 'churn_median_abs_dz_m': churn}
    (a_.out/f'churn_{a_.seed}_{a_.arm}.json').write_text(json.dumps(out, indent=1))
    print('done', a_.seed, a_.arm, 'identical', all(ident.values()) if ident else None, f'({len(ident)} epochs)',
          f't={sim.t:+.1f}', flush=True)


if __name__ == '__main__':
    main()
