"""Pass 115 (rule.md, written first): replay confirmation seed 2001 under the pass 114 arm (therm_read 'nearest') exactly as
the sweep ran it, and name the sub-step that first makes oceanic crust thinner than 6,999 m. Integrity only: no terrain
measure is read. Run from the repo root with NUMBA_NUM_THREADS=2:
  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p115-basement\\replay.py [--stop -95] [--dump T]
--dump T saves the world and plate state at the start of the step that ends at time T (dump_<T>.npz is not tracked)."""
import argparse
import pickle
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim

HERE = Path(__file__).resolve().parent
ARCH = Path('outputs/planet-calibration/sweep-20261128-134224/therm_read-nearest/seed2001/snapshots')
LIM = 6999.
METHODS = ('_update_rasters', '_backarc_strips', '_separate_pieces', '_merge_events', '_split_events')


def thin_plate(sim):
    out = {}
    for pl in sim.plates:
        m = pl.mask & ~pl.cont & (pl.thick < LIM)
        for j in np.flatnonzero(m):
            out[(pl.id, int(j))] = float(pl.thick[j])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stop', type=float, default=-95.)
    ap.add_argument('--dump', type=float, default=None)
    a = ap.parse_args()
    g = CubeSphere(217)
    sim = PlateSim(g, seed=2001, t0=-250., params={'therm_read': 'nearest', 'threads': 2})
    sim.state()
    log = []

    def wrap(name):
        orig = getattr(sim, name)

        def f(*args, **kw):
            if name == '_update_rasters':
                w = sim.world
                wt = (~w['cont']) & (w['thick'] < LIM)
                if wt.any():
                    i = np.flatnonzero(wt)
                    log.append(f't {sim.t:+.1f} world at _update_rasters entry: {i.size} oceanic nodes < {LIM:.0f} m, '
                               f'min {w["thick"][i].min():.1f}, new_crust {int(sim.new_crust[i].sum())}, '
                               f'dthick there {np.round(args[0][i][:6], 2).tolist()}, nodes {i[:6].tolist()}')
            b = thin_plate(sim)
            r = orig(*args, **kw)
            after = thin_plate(sim)
            new = {k: v for k, v in after.items() if k not in b or v < b[k]-1e-3}
            if new:
                ks = list(new)[:6]
                log.append(f't {sim.t:+.1f} {name}: {len(new)} plate oceanic nodes newly / further below {LIM:.0f} m, '
                           f'min {min(new.values()):.1f}; first {[(k, round(new[k], 1), round(b.get(k, np.nan), 1)) for k in ks]}')
            return r
        setattr(sim, name, f)
    for n in METHODS:
        wrap(n)
    orig_ret = sim._tent_return

    def ret(k, pl, wn, d, name, geometry):
        J, inc = orig_ret(k, pl, wn, d, name, geometry)
        if name == 'thick':
            oc = ~pl.cont[J]
            t1 = pl.thick[J].astype(np.float64)+inc
            bad = oc & (t1 < LIM) & (inc < 0)
            if bad.any():
                log.append(f't {sim.t:+.1f} _tent_return plate {pl.id}: {int(bad.sum())} oceanic nodes taken below '
                           f'{LIM:.0f} m, min {t1[bad].min():.1f}, before {pl.thick[J][bad][:4].tolist()}')
        return J, inc
    sim._tent_return = ret
    orig_er = sim._erode
    last = {}

    def er(th):
        e_cont, dsed = orig_er(th)
        last['e'] = e_cont.copy()
        return e_cont, dsed
    sim._erode = er
    orig_up = sim._update_rasters

    def up(dthick, idx, dsed=None, drock=None):
        w = sim.world
        i = np.flatnonzero((~w['cont']) & (w['thick'] < LIM))
        if i.size and 'e' in last:
            log.append(f't {sim.t:+.1f} split at those nodes: dthick {np.round(dthick[i][:6], 2).tolist()}, '
                       f'erosion cut {np.round(last["e"][i][:6], 2).tolist()}, new_crust {sim.new_crust[i][:6].astype(int).tolist()}, '
                       f'sediment {np.round(w["sed"][i][:6], 1).tolist()}, sea {getattr(sim, "sea_level", 0.):.0f}')
        return orig_up(dthick, idx, dsed, drock)
    sim._update_rasters = up
    while sim.t < a.stop-1e-9:
        if a.dump is not None and abs(sim.t+1.-a.dump) < 1e-6:
            with open(HERE/f'dump_{a.dump:+.0f}.pkl', 'wb') as fh:
                pickle.dump({'t': sim.t, 'world': sim.world, 'plates': sim.plates, 'new_crust': sim.new_crust,
                             'owner_slot': sim.owner_slot}, fh)
        n0 = len(log)
        sim.step()
        st = sim.state()
        for line in log[n0:]:
            print(line, flush=True)
        f = ARCH/f't{sim.t:+07.1f}.npz'
        if f.exists():
            with np.load(f) as z:
                bad = [k for k, v in st.items() if k in z.files and not np.array_equal(z[k], v, equal_nan=True)]
            print(f't {sim.t:+.1f} snapshot: {"IDENTICAL" if not bad else "DIFFERENT " + str(bad)}; plate oceanic '
                  f'nodes < {LIM:.0f} m now {len(thin_plate(sim))}', flush=True)
            if bad:
                raise SystemExit(1)
    print('done at', sim.t)


if __name__ == '__main__':
    main()
