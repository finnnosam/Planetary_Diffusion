r"""Pass 131 (journal 184): replay one development seed on today's default to -40 Myr (checked against the sweep's
snapshots), then 40 frozen-plate steps on today's default (pass 130's F0), recording on continental nodes the kernel's
intended surface change (e_cont + dsed from _erode) and the realised change (the step's end elevation less _erode's
starting elevation), summed over the frozen steps. Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p131-dig\dig_trace.py --seed 1001"""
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


class Probe(PlateSim):
    freeze = False
    last_dz = None

    def _update_motion(self):
        super()._update_motion()
        if self.freeze:
            for pl in self.plates:
                pl.speed = 0.

    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        self.last_dz = np.where(self.world['cont'], e+dsed, 0.)
        return e, dsed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    a_ = ap.parse_args()
    a_.out.mkdir(parents=True, exist_ok=True)
    g = CubeSphere(217)
    sim = Probe(g, seed=a_.seed, t0=-250., params={'threads': 2.0})
    sim.state()
    ident = {}
    K = np.zeros(g.size); C = np.zeros(g.size); gap = np.zeros(g.size)
    z_start = z_prev_end = None
    for s in range(250):
        if s == 210:
            sim.freeze = True
            for pl in sim.plates:
                pl.speed = 0.
        sim.step()
        st = sim.state()
        z = st['elevation_m'].astype(np.float64)
        t = int(round(sim.t))
        if s < 210 and t % 10 == 0:
            ref = REF/f'seed{a_.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
            if ref.exists():
                ident[t] = bool(np.array_equal(np.load(ref)['elevation_m'], st['elevation_m']))
        if s == 209:
            z_start = z.copy(); z_prev_end = z.copy()
        if s >= 210:
            cont = sim.world['cont']
            dk = sim.last_dz
            dr = z-sim.z_last
            K += np.where(cont, dk, 0.); C += np.where(cont, dr-dk, 0.)
            gap += sim.z_last-z_prev_end                 # change between the last step's end and this step's erosion start
            z_prev_end = z.copy()
    np.savez_compressed(a_.out/f'dig_{a_.seed}.npz', K=K, C=C, gap=gap, z_start=z_start, z_end=z,
                        cont=sim.world['cont'])
    (a_.out/f'dig_{a_.seed}.json').write_text(json.dumps({'seed': a_.seed, 'identical_before_freeze': ident}, indent=1))
    print('done', a_.seed, 'identical', all(ident.values()) if ident else None, f'({len(ident)} epochs)', flush=True)


if __name__ == '__main__':
    main()
