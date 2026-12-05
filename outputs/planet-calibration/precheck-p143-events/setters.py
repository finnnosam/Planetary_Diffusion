"""Pass 143 (journal 200): what completes a hole. Replays a run (its own params; claim_rule from the command line) and
records, for every plate node, which code path set it last and at which step: the initial plates, the raster
update's new nodes (over new crust), plate_holes, backarc strips, merge, merge's hidden-crust carrying, welds of
detached pieces, splits. For every node plate_holes refills with continental crust, the refill is classed by the
code path that set its most recently set neighbour (the one that closed the hole), and by the world cell over it.
  python outputs/planet-calibration/precheck-p143-events/setters.py <seed dir> <rule> [t_end]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
import planet_tectonics.composition as C
from planet_tectonics.plates import PlateSim

sd = Path(sys.argv[1]); rule = sys.argv[2]; t_end = float(sys.argv[3]) if len(sys.argv) > 3 else 0.
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
params['claim_rule'] = rule
g = CubeSphere(st['n'])
a = g.area
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
CODES = ['initial', 'update: new node', 'holes', 'backarc strip', 'merge', 'merge: hidden carried', 'weld of a piece',
         'split', 'other']
BY, AT = {}, {}                                    # plate id -> code / counter of the call that last set each node
clock = [0]
OUT = {}


def sync(code, before):
    clock[0] += 1
    for pl in sim.plates:
        if pl.id not in BY:
            BY[pl.id] = np.where(pl.mask, CODES.index('split') if clock[0] > 1 else 0, 0).astype(np.int8)
            AT[pl.id] = np.where(pl.mask, clock[0], -1)
            continue
        m0 = before.get(pl.id)
        if m0 is None:
            continue
        got = pl.mask & ~m0
        BY[pl.id][got] = code; AT[pl.id][got] = clock[0]


def masks():
    return {pl.id: pl.mask.copy() for pl in sim.plates}


def wrap(obj, name, code):
    f = getattr(obj, name)

    def w(*args, **kw):
        b = masks()
        r = f(*args, **kw)
        sync(CODES.index(code), b)
        return r
    setattr(obj, name, w)


orig_holes = C.plate_holes


def holes(mask, nbr):
    h, s = orig_holes(mask, nbr)
    pl = next((q for q in sim.plates if q.mask is mask), None)
    if pl is None or not h.any():
        return h, s
    clock[0] += 1
    if pl.id not in BY:
        BY[pl.id] = np.zeros(g.size, np.int8); AT[pl.id] = np.where(mask, clock[0], -1)
    # nodes set in this update before the refill: new nodes (pass 2 sets them just before plate_holes)
    m_prev = LASTM.get(pl.id)
    if m_prev is not None:
        got = mask & ~m_prev & (AT[pl.id] < UPD[0])
        BY[pl.id][got] = CODES.index('update: new node'); AT[pl.id][got] = clock[0]
    hh = np.flatnonzero(h)
    v = pl.thick[s[hh]].astype(np.float64)*a[hh]*pl.cont[s[hh]]
    nb = nbr[hh]
    at = np.where(nb >= 0, AT[pl.id][np.where(nb >= 0, nb, 0)], -2)
    last = np.take_along_axis(nb, np.argmax(at, 1)[:, None], 1)[:, 0]
    by = BY[pl.id][last]
    k = sim.plates.index(pl)
    wn = sim._forward_nodes(pl)[hh]
    o = sim.owner_slot[wn]
    where = np.where(sim.new_crust[wn], 'new crust', np.where(o == k, 'this plate', 'another plate'))
    where = np.char.add(where, np.where(sim.world['cont'][wn], ', continental', ', oceanic'))
    for c, wh, vv in zip(by, where, v):
        if vv > 0:
            key = (CODES[c], str(wh))
            OUT[key] = OUT.get(key, 0.)+vv/1e9
    BY[pl.id][hh] = CODES.index('holes'); AT[pl.id][hh] = clock[0]+1
    return h, s


LASTM, UPD = {}, [0]
orig_update = sim._update_rasters


def update(*args, **kw):
    clock[0] += 1; UPD[0] = clock[0]
    for pl in sim.plates:
        if pl.id not in BY:
            BY[pl.id] = np.where(pl.mask, CODES.index('split'), 0).astype(np.int8); AT[pl.id] = np.where(pl.mask, clock[0], -1)
    LASTM.clear(); LASTM.update(masks())
    r = orig_update(*args, **kw)
    for pl in sim.plates:                            # new nodes in plates that had no hole this step
        got = pl.mask & ~LASTM[pl.id] & (AT[pl.id] < UPD[0])
        BY[pl.id][got] = CODES.index('update: new node'); AT[pl.id][got] = clock[0]
    return r


C.plate_holes = holes
sim._update_rasters = update
for name, code in (('_backarc_strips', 'backarc strip'), ('merge', 'merge'), ('_carry_hidden', 'merge: hidden carried'),
                   ('_weld', 'weld of a piece'), ('split', 'split')):
    if hasattr(sim, name):
        wrap(sim, name, code)
sync(0, {})
while sim.t < t_end-1e-6:
    sim.step()
yr = (sim.t+st['years'])*1e6
tot = sum(OUT.values())
print(f"{sd} replayed under {rule!r} to {sim.t:+.0f} Myr; ledger holes {sim.ledger.get('holes', 0.)/1e9/yr:+.4f} km3/yr")
print(f"continental refills {tot:.0f} km3, by what set the hole's last neighbour and the world cell over it:")
for (c, wh), v in sorted(OUT.items(), key=lambda x: -x[1]):
    print(f"   {c:24s} {wh:28s} {v:10.0f} km3  ({v/max(tot, 1e-9):.2f})")
by_c = {}
for (c, wh), v in OUT.items():
    by_c[c] = by_c.get(c, 0.)+v
print("   by setter: " + ", ".join(f"{c} {v/max(tot, 1e-9):.2f}" for c, v in sorted(by_c.items(), key=lambda x: -x[1])))
