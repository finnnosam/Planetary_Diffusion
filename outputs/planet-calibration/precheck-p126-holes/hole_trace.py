"""Pass 126 (journal 179): every plate-hole fill's continental crust, classed by how the hole came about. Run from the
repo root:

  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p126-holes\\hole_trace.py --seed 1001 \\
      --ref outputs/planet-calibration/sweep-20261129-105918/merge_hidden-stack

A replay of one trajectory (PARAMS plus --param, threads 2, state() after every step, as the sweep runs). The observer
wraps composition.plate_holes and reads its caller's arrays (_update_rasters: pl, gone, the pass-1 booking cc1 / th1)
after the call; it changes no value. Classes of a filled node h:
  consumed_collision  consumed this step, its continental crust booked out as collision volume
  consumed_subducted  consumed this step, its continental crust booked as subducted
  consumed_ocean      consumed this step as oceanic crust
  older               unset before this step, enclosed now
Created volume = the source column's thickness x the hole's area where the source is continental (the 'holes' ledger)."""
import argparse
import json
import os
import sys
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import composition
from planet_tectonics.plates import PARAMS, PlateSim

HERE = Path(__file__).resolve().parent
CLASSES = ('consumed_collision', 'consumed_subducted', 'consumed_ocean', 'older')


def param(kv):
    k, v = kv.split('=', 1)
    d = PARAMS[k]
    if isinstance(d, bool):
        return k, v.lower() in ('1', 'true', 'yes')
    return k, (type(d)(v) if d is not None else float(v))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--ref', type=Path, required=True)
    ap.add_argument('--param', action='append', default=[])
    ap.add_argument('--years', type=float, default=250.)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    a_ = ap.parse_args()
    a_.out.mkdir(parents=True, exist_ok=True)
    params = {'threads': 2.0, **dict(param(kv) for kv in a_.param)}
    g = CubeSphere(217)
    a = g.area.astype(np.float64)
    sim = PlateSim(g, seed=a_.seed, t0=-a_.years, params=params)
    acc = {c: 0. for c in CLASSES}
    cnt = {c: 0 for c in CLASSES}
    thk = {c: 0. for c in CLASSES}
    extra = {'fills': 0, 'calls_with_fill': 0, 'world_cont_nodes': 0, 'hidden_count_at_fill': {}}
    series = []
    orig = composition.plate_holes

    def wrapped(mask, nbr):
        hole, src = orig(mask, nbr)
        if hole.any():
            L = sys._getframe(1).f_locals
            pl, gone, cc1, th1, wn = L['pl'], L['gone'], L['cc1'], L['th1'], L['wn']
            h = np.flatnonzero(hole); s = src[h]
            made = np.where(pl.cont[s], pl.thick[s].astype(np.float64), 0.)*a[h]
            gn, c1, t1 = gone[h], cc1[h], th1[h] > 0
            cls = {'consumed_collision': gn & c1, 'consumed_subducted': gn & ~c1 & t1, 'consumed_ocean': gn & ~t1,
                   'older': ~gn}
            for c, m in cls.items():
                acc[c] += float(made[m].sum()); cnt[c] += int(m.sum())
                thk[c] += float((np.where(pl.cont[s], pl.thick[s], 0.)*a[h])[m].sum())
            extra['fills'] += int(h.size); extra['calls_with_fill'] += 1
            extra['world_cont_nodes'] += int(sim.world['cont'][wn[h]].sum())
            for u in np.asarray(pl.under[h]).tolist():
                extra['hidden_count_at_fill'][str(u)] = extra['hidden_count_at_fill'].get(str(u), 0)+1
        return hole, src
    composition.plate_holes = wrapped

    sim.state()
    ident = {}
    for s in range(int(round(a_.years/sim.p['dt_myr']))):
        sim.step()
        st = sim.state()
        t = int(round(sim.t))
        if t % 10 == 0:
            ref = a_.ref/f'seed{a_.seed}'/'snapshots'/f't{sim.t:+07.1f}.npz'
            if ref.exists():
                ident[t] = bool(np.array_equal(np.load(ref)['elevation_m'], st['elevation_m']))
                if not ident[t]:
                    print(f'{a_.seed} t={t} DIFFERS from the sweep', flush=True)
            series.append({'t': t, **{c: acc[c] for c in CLASSES}, 'ledger_holes': sim.ledger.get('holes', 0.)})
            print(f"{a_.seed} t={t} fills {extra['fills']} | " + ' '.join(f'{c} {acc[c]/1e9:.3g}' for c in CLASSES)
                  + f" km3 | ledger {sim.ledger.get('holes', 0.)/1e9:.3g}", flush=True)
    out = {'seed': a_.seed, 'params': params, 'ref': str(a_.ref), 'identical_to_sweep': ident, 'created_m3': acc,
           'count': cnt, 'extra': extra, 'ledger_holes_m3': sim.ledger.get('holes', 0.), 'series': series}
    (a_.out/f'holes_{a_.seed}.json').write_text(json.dumps(out, indent=1))
    print('done', a_.seed, 'identical', all(ident.values()) if ident else None, f'({len(ident)} epochs)', flush=True)


if __name__ == '__main__':
    main()
