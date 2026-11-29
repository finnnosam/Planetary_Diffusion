"""Pass 125 (journal 178): every plate merge's change of continental crust volume, split into the four terms of
EventsMixin.merge (hidden, ocean, sampling, fill). Run from the repo root:

  .venv\\Scripts\\python.exe -B outputs\\planet-calibration\\precheck-p125-merge\\merge_trace.py --seed 1001 \\
      --ref outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest [--param thickening_local_isostasy=True]

A replay of one trajectory (PARAMS plus --param, threads 2, state() after every step, as the sweep runs). The observer
wraps sim.merge, reads arrays before and after the call, and changes no value: the replay's elevation is compared
with the sweep's saved snapshot at every saved 10 Myr epoch.
  hidden   the small plate's continental crust whose world position another plate owns (never read: lost)
  ocean    the small plate's continental crust read where the big plate already holds oceanic crust (dropped)
  sampling the small plate's continental crust in its own territory less what the big plate's nodes read of it
  fill     the closure: actual change - (read + stacked) + the small plate's whole continental volume
  change   = -hidden - ocean - sampling + fill (an identity), and equal to the ledger's 'merge' increment
"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PARAMS, PlateSim

HERE = Path(__file__).resolve().parent


def param(kv):
    k, v = kv.split('=', 1)
    d = PARAMS[k]
    if isinstance(d, bool):
        return k, v.lower() in ('1', 'true', 'yes')
    return k, (type(d)(v) if d is not None else float(v))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--ref', type=Path, required=True, help='the sweep arm folder this replay must equal')
    ap.add_argument('--param', action='append', default=[])
    ap.add_argument('--years', type=float, default=250.)
    ap.add_argument('--out', type=Path, default=HERE/'runs')
    ap.add_argument('--tag', default='')
    a_ = ap.parse_args()
    a_.out.mkdir(parents=True, exist_ok=True)
    params = {'threads': 2.0, **dict(param(kv) for kv in a_.param)}
    g = CubeSphere(217)
    a = g.area.astype(np.float64)
    sim = PlateSim(g, seed=a_.seed, t0=-a_.years, params=params)
    rows = []
    orig = sim.merge

    def vol(pl, m):
        return float((a[m]*pl.thick[m].astype(np.float64)).sum())

    def merge(big, small):
        live_s = small.mask & small.cont
        V_small = vol(small, live_s)
        own_s = sim.owner[sim._forward_nodes(small)]
        hid = live_s & (own_s != small.id)
        hid_big = hid & (own_s == big.id)
        terr = live_s & (own_s == small.id)
        wk = sim._forward_nodes(big)
        k = np.flatnonzero(sim.owner[wk] == small.id)
        j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
        ok = small.mask[j]
        k, j = k[ok], j[ok]
        free = ~big.mask[k]
        sc = small.cont[j]
        th = small.thick[j].astype(np.float64)*a[k]
        V_read = float(th[free & sc].sum())
        V_both = float(th[~free & sc & big.cont[k]].sum())
        V_ocean = float(th[~free & sc & ~big.cont[k]].sum())
        V_terr = vol(small, terr)
        L_hid = vol(small, hid)
        led0 = sim.ledger.get('merge', 0.)
        v0 = sim.continental_volume()
        orig(big, small)
        dV = sim.continental_volume()-v0
        dled = sim.ledger.get('merge', 0.)-led0
        L_samp = V_terr-(V_read+V_both+V_ocean)
        G_fill = dV-(V_read+V_both)+V_small
        rows.append({'t': float(sim.t), 'big': int(big.id), 'small': int(small.id),
                     'small_area_mkm2': float(a[small.mask].sum()/1e12),
                     'V_small': V_small, 'hidden': L_hid, 'hidden_under_big': vol(small, hid_big), 'ocean': V_ocean,
                     'sampling': L_samp, 'fill': G_fill, 'change': dV, 'ledger_change': dled,
                     'read': V_read, 'stacked': V_both,
                     'hidden_area_mkm2': float(a[hid].sum()/1e12),
                     'hidden_mean_thick_m': L_hid/float(a[hid].sum()) if hid.any() else 0.,
                     'small_mean_thick_m': V_small/float(a[live_s].sum()) if live_s.any() else 0.})
        r = rows[-1]
        print(f"{a_.seed}{a_.tag} t={sim.t:+.0f} merge {small.id}->{big.id}: change {dV/1e9:+.1f} km3 = -hidden "
              f"{L_hid/1e9:.1f} - ocean {V_ocean/1e9:.1f} - sampling {L_samp/1e9:+.1f} + fill {G_fill/1e9:+.1f} "
              f"(ledger {dled/1e9:+.1f})", flush=True)
    sim.merge = merge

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
                    print(f'{a_.seed}{a_.tag} t={t} DIFFERS from the sweep', flush=True)
    out = {'seed': a_.seed, 'params': {k: v for k, v in params.items()}, 'ref': str(a_.ref),
           'identical_to_sweep': ident, 'merges': rows, 'ledger_merge_m3': sim.ledger.get('merge', 0.)}
    (a_.out/f'merge_{a_.seed}{a_.tag}.json').write_text(json.dumps(out, indent=1))
    print('done', a_.seed, a_.tag, 'merges', len(rows), 'identical', all(ident.values()) if ident else None,
          f'({len(ident)} epochs)', flush=True)


if __name__ == '__main__':
    main()
