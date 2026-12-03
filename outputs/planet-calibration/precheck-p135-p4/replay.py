r"""Pass 135 (journal 190 sec. 1 B): replay one arm of pass 134's development sweep (sweep-20261202-204309) on one
seed at threads 2, checking every saved epoch's elevation against the sweep, and record over the last 40 steps the
gross removal (crust cut + sediment lost, solid m per 1 Myr step) on continental land, by class per step: young
orogen (orogeny < 50 Myr before: erodibility >= 0.46), its thick part (crust >= 45 km), other land; by height band
for the young orogen; and per-class histograms of log10 rate (area-weighted). Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p135-p4\replay.py --seed 1001 --arm True"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim

HERE = Path(__file__).resolve().parent
SWEEP = Path('outputs/planet-calibration/sweep-20261202-204309')
CLASSES = ('young', 'young_thick', 'other')
BANDS = (0., 1000., 2000., 3000., np.inf)
EDGES = np.linspace(-2., 5., 141)                 # log10 m/Myr; removal below 0.01 m/Myr goes to the first bin


class Probe(PlateSim):
    rec = None

    def _erode(self, thick):
        e, dsed = super()._erode(thick)
        if self.rec is not None:
            w, p, a = self.world, self.p, self.g.area
            cont = w['cont']; land = cont & (self.z_last > 0)
            since = np.where(np.isnan(w['orog']), np.inf, self.t-w['orog'])
            young = land & (since < p['orogen_erodibility_tau_myr'])
            rate = (np.maximum(-e, 0.)+np.maximum(-dsed, 0.))/p['dt_myr']
            m = {'young': young, 'young_thick': young & (thick >= 45e3), 'other': land & ~young}
            R = self.rec
            for k, s in m.items():
                R[k]['area'] += float(a[s].sum()); R[k]['vol'] += float((rate*a)[s].sum())
                R[k]['hist'] += np.histogram(np.log10(np.maximum(rate[s], 1e-2)), EDGES, weights=a[s])[0]
            for i in range(len(BANDS)-1):
                s = young & (self.z_last >= BANDS[i]) & (self.z_last < BANDS[i+1])
                R['bands'][i][0] += float(a[s].sum()); R['bands'][i][1] += float((rate*a)[s].sum())
            R['steps'] += 1
        return e, dsed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--arm', choices=('False', 'True'), required=True)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    a_ = ap.parse_args()
    a_.out.mkdir(parents=True, exist_ok=True)
    ref = SWEEP/f'thickening_local_isostasy-{a_.arm}'/f'seed{a_.seed}'/'snapshots'
    g = CubeSphere(217)
    sim = Probe(g, seed=a_.seed, t0=-250., params={'threads': 2.0, 'thickening_local_isostasy': a_.arm == 'True'})
    sim.state()
    ident = {}
    for s in range(250):
        if s == 210:
            sim.rec = {k: {'area': 0., 'vol': 0., 'hist': np.zeros(len(EDGES)-1)} for k in CLASSES}
            sim.rec['bands'] = [[0., 0.] for _ in range(len(BANDS)-1)]
            sim.rec['steps'] = 0
        sim.step()
        st = sim.state()
        f = ref/f't{sim.t:+07.1f}.npz'
        if f.exists():
            ident[f'{sim.t:+.0f}'] = bool(np.array_equal(np.load(f)['elevation_m'], st['elevation_m']))
    R = sim.rec
    out = {'seed': a_.seed, 'arm': a_.arm, 'identical': all(ident.values()), 'epochs': len(ident), 'ident': ident,
           'steps': R['steps'], 'edges': EDGES.tolist(),
           'classes': {k: {'area_m2_steps': R[k]['area'], 'vol_m3_per_myr': R[k]['vol'], 'hist': R[k]['hist'].tolist()}
                       for k in CLASSES},
           'bands': R['bands']}
    (a_.out/f'replay_{a_.arm}_{a_.seed}.json').write_text(json.dumps(out))
    print('done', a_.seed, a_.arm, 'identical', out['identical'], f"({len(ident)} epochs)", flush=True)


if __name__ == '__main__':
    main()
