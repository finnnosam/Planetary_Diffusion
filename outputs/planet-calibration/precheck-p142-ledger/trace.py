"""Pass 142 (journal 199) Q2: which continental plate nodes are consumed where the world is oceanic ('cont_subducted'),
step by step. Replays a run (its own params) to <t_start>, then traces <steps> steps under claim_rule 'coverage' and,
from the same state, under 'nearest'. Each node about to be consumed with the world oceanic over it is classed by the
world cell its forward map lands on:
  gap          the cell is new crust (no plate claims it)
  contested    the cell is claimed by two or more plates and another plate won it
  covered-by   one plate owns the cell alone and it is not this one: split by this plate's coverage of the cell
               (f_k) against the owner's (f_o) and their sum S, and by whether this plate's nearest-node claim would
               have held the cell ('nearest would claim')
  python outputs/planet-calibration/precheck-p142-ledger/trace.py <seed dir> <t_start> [steps] [rule]
(the replay is deterministic: run once per rule; the simulation cannot be deep-copied)"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim

sd = Path(sys.argv[1]); t1 = float(sys.argv[2]); steps = int(sys.argv[3]) if len(sys.argv) > 3 else 10
RULE = sys.argv[4] if len(sys.argv) > 4 else 'coverage'
import inspect
from planet_tectonics import composition as _C
FIXED = "hidden &= ~(pl.cont & ~w['cont'][wn])" in inspect.getsource(_C)   # the code has pass 142's fix
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
params['claim_rule'] = 'coverage'
g = CubeSphere(st['n'])
a = g.area
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
wa = np.concatenate([a[:, None], np.where(g.nbr >= 0, a[nb], 0.)], 1)


def coverage(sim, k, cells):
    """plate k's coverage of the world cells, as _coverage_claims computes it"""
    pl = sim.plates[k]
    sub = sim._sub_points()
    cs = fields.nearest_nodes(g, sub[cells].reshape(-1, 3)@pl.Q).reshape(cells.size, 9)
    hood = np.concatenate([cs[:, :, None], nb[cs]], 2)
    inh = pl.mask[hood]
    return ((inh*wa[cs]).sum(2)/wa[cs].sum(2)).mean(1)


def trace(sim, rule, n):
    sim.p['claim_rule'] = rule
    tot = {}
    c0 = sim.ledger.get('cont_subducted', 0.)
    orig_claims, orig_update = sim._claims, sim._update_rasters
    seen = {}

    def claims():
        idx, cl = orig_claims()
        seen['claimed'] = cl
        seen['nearest'] = np.stack([pl.mask[fields.nearest_nodes(g, g.xyz@pl.Q)] for pl in sim.plates])
        return idx, cl

    def update(dthick, idx, dsed=None, drock=None):
        w, p = sim.world, sim.p
        ncl = seen['claimed'].sum(0)
        for k, pl in enumerate(sim.plates):
            wn = sim._forward_nodes(pl)
            own = sim.owner_slot[wn] == k
            hidden = pl.mask & ~own
            if rule == 'coverage':
                hidden &= ~sim._read_by_own(k, idx)
                if FIXED:                                 # pass 142's fix (composition._update_rasters)
                    hidden &= ~(pl.cont & ~w['cont'][wn])
            gone = hidden & (pl.under+1 > p['hidden_steps'])
            if p.get('isolated_hidden', 'consume') == 'keep' and gone.any():
                ok = g.nbr >= 0
                stay = pl.mask & ~gone
                gone &= ~np.where(ok, stay[np.where(ok, g.nbr, 0)], True).all(1)
            lost = np.flatnonzero(gone & pl.cont & ~w['cont'][wn])
            if not lost.size:
                continue
            c = wn[lost]
            v = pl.thick[lost].astype(np.float64)*a[lost]
            o = sim.owner_slot[c]
            gap = sim.new_crust[c] | (o < 0)
            cont = ~gap & (ncl[c] >= 2)
            cov = ~gap & ~cont
            def book(name, m):
                tot[name] = tot.get(name, 0.)+float(v[m].sum())
            book('gap', gap); book('contested', cont)
            if cov.any():
                fk = coverage(sim, k, c[cov]); fo = np.array([coverage(sim, int(oo), np.array([cc]))[0]
                                                             for oo, cc in zip(o[cov], c[cov])])
                S = fk+fo
                vv = v[cov]
                near = seen['nearest'][k, c[cov]]
                for nm, m in (('covered-by: f_k = 0', fk == 0), ('covered-by: 0 < f_k < 1/2', (fk > 0) & (fk < .5)),
                              ('covered-by: f_k >= 1/2', fk >= .5)):
                    tot[nm] = tot.get(nm, 0.)+float(vv[m].sum())
                tot['  of covered-by: S > 1 (overlap)'] = tot.get('  of covered-by: S > 1 (overlap)', 0.)+float(vv[S > 1].sum())
                tot['  of covered-by: nearest would claim'] = tot.get('  of covered-by: nearest would claim', 0.)+float(vv[near].sum())
        return orig_update(dthick, idx, dsed, drock)

    sim._claims, sim._update_rasters = claims, update
    for _ in range(n):
        sim._forward_cache = {}
        sim.step()
    sim._claims, sim._update_rasters = orig_claims, orig_update
    booked = -(sim.ledger.get('cont_subducted', 0.)-c0)
    print(f"{rule}: cont_subducted over {n} steps {booked/1e9:.0f} km3 ({booked/1e9/n:.1f} km3 per step)")
    whole = sum(v for k, v in tot.items() if not k.startswith('  '))
    for k, v in tot.items():
        print(f"   {k:40s} {v/1e9:8.0f} km3  ({v/max(whole, 1):.2f} of the traced)")
    print(f"   traced in all {whole/1e9:.0f} km3 (pass 1's values; the ledger books them after pass 2's increments)")


sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
while sim.t < t1-1e-6:
    sim.step()
print(f"{sd} replayed under 'coverage' to {sim.t:+.0f} Myr; tracing {steps} steps under {RULE!r}", flush=True)
trace(sim, RULE, steps)
