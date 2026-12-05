"""Pass 143 (journal 200): the continental crust that hole refills and merges make, decomposed as it happens over a
whole replayed run (a run's own params; claim_rule from the command line).
Holes: each node plate_holes refills with continental crust (the ledger's 'holes': the copied neighbour's thickness x
area), classed by the node's state when the step's raster update began: consumed this step (set then, gone now; split
by the world crust over it: continental = its crust went to another plate as collision volume) or unset before.
Merges: each merge's ledger change split into copied (small's crust written to big's free nodes), stacked (small's
thickness added where both hold continent), seam and other (the rest: the seam fill of big's unset nodes inside the
welded territory, hidden-crust carrying), minus small's continental crust before; with the duplication (small nodes
written to more than one big node) and the dropped part (small's crust no big node maps to).
  python outputs/planet-calibration/precheck-p143-events/events.py <seed dir> <rule> [t_end]"""
import glob
import json
import sys

sys.path[:0] = glob.glob('packages/*/src')
from pathlib import Path

import numpy as np

from planet_grid import fields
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

W = {}                                               # refills by the world cell's owner
H = {}                                               # hole classes -> km3
M = {'copied': 0., 'stacked': 0., 'seam and other': 0., 'small before': 0., 'ledger merge': 0., 'duplicated': 0.,
     'dropped': 0., 'merges': 0}
start = {}
orig_update, orig_holes, orig_merge = sim._update_rasters, C.plate_holes, sim.merge


WHY = {}                                             # plate id -> how each unset node was removed (earlier steps)
NAMES = ['unset before: never set (initial plates)', 'unset before: removed in a collision (continent under continent)',
         'unset before: removed continental, world oceanic', 'unset before: removed oceanic',
         'unset before: removed between updates (split, piece)', 'unset before: outside a new plate when it was split off']
LAST = {}                                            # plate id -> mask at the end of its last update


def update(dthick, idx, dsed=None, drock=None):
    start.clear()
    for pl in sim.plates:
        start[id(pl.mask)] = (pl, pl.mask.copy(), pl.cont.copy())
        if pl.id not in WHY:
            WHY[pl.id] = np.where(pl.mask, 0, 5 if LAST else 0).astype(np.int8)
        elif pl.id in LAST:
            WHY[pl.id][LAST[pl.id] & ~pl.mask] = 4
    r = orig_update(dthick, idx, dsed, drock)
    for pl in sim.plates:
        LAST[pl.id] = pl.mask.copy()
    for pl, m0, c0 in start.values():
        gone = m0 & ~pl.mask
        if gone.any():
            wc = sim.world['cont'][sim._forward_nodes(pl)]
            WHY[pl.id][gone] = np.where(c0[gone] & wc[gone], 1, np.where(c0[gone], 2, 3))
    return r


def holes(mask, nbr):
    hole, src = orig_holes(mask, nbr)
    rec = start.get(id(mask))
    if rec is not None and hole.any():
        pl, m0, c0 = rec
        h = np.flatnonzero(hole); s = src[h]
        v = pl.thick[s].astype(np.float64)*a[h]*pl.cont[s]
        wn = sim._forward_nodes(pl)[h]
        wc = sim.world['cont'][wn]
        why = WHY.get(pl.id, np.zeros(g.size, np.int8))[h]
        cls = np.where(~m0[h], np.array(NAMES)[why],
                       np.where(c0[h] & wc, 'consumed this step: continental, world continental (collision)',
                                np.where(c0[h], 'consumed this step: continental, world oceanic',
                                         'consumed this step: was oceanic')))
        for c in np.unique(cls):
            H[c] = H.get(c, 0.)+float(v[cls == c].sum())/1e9
        k = sim.plates.index(pl)                     # the world cell over the refilled node: whose is it?
        o = sim.owner_slot[wn]
        oc = np.where(sim.new_crust[wn], 'new crust', np.where(o == k, 'this plate', 'another plate'))
        oc = np.char.add(oc, np.where(wc, ', continental', ', oceanic'))
        for c in np.unique(oc):
            W[c] = W.get(c, 0.)+float(v[oc == c].sum())/1e9
        nh = int((v > 0).sum()); W['nodes'] = W.get('nodes', 0)+nh
    return hole, src


def merge(big, small):
    wk = sim._forward_nodes(big)
    k = np.flatnonzero(sim.owner[wk] == small.id)
    j = fields.nearest_nodes(g, (g.xyz[k]@big.Q.T)@small.Q)
    ok = small.mask[j]; k, j = k[ok], j[ok]
    free = ~big.mask[k]
    both = ~free & small.cont[j] & big.cont[k]
    copied = float((small.thick[j[free]]*a[k[free]]*small.cont[j[free]]).sum())
    stacked = float((small.thick[j[both]]*a[k[both]]).sum())
    used = np.unique(j[free | both])
    src_unique = float((small.thick[used]*a[used]*small.cont[used]).sum())
    before = float((small.thick*a*(small.mask & small.cont)).sum())
    L0 = sim.ledger.get('merge', 0.)
    r = orig_merge(big, small)
    dL = sim.ledger.get('merge', 0.)-L0
    M['copied'] += copied/1e9; M['stacked'] += stacked/1e9; M['small before'] += before/1e9
    M['seam and other'] += (dL-copied-stacked+before)/1e9; M['ledger merge'] += dL/1e9
    M['duplicated'] += (copied+stacked-src_unique)/1e9; M['dropped'] += (before-src_unique)/1e9; M['merges'] += 1
    return r


C.plate_holes = holes
sim._update_rasters, sim.merge = update, merge
while sim.t < t_end-1e-6:
    sim.step()
yr = (sim.t+st['years'])*1e6
print(f"{sd} replayed under {rule!r} to {sim.t:+.0f} Myr; ledger holes {sim.ledger.get('holes', 0.)/1e9/yr:+.4f}, "
      f"merge {sim.ledger.get('merge', 0.)/1e9/yr:+.4f} km3/yr")
tot = sum(H.values())
print(f"holes refilled with continent: {tot:.0f} km3 ({tot/yr:+.4f} km3/yr)")
for c, v in sorted(H.items(), key=lambda x: -x[1]):
    print(f"   {c:62s} {v:10.0f} km3  ({v/max(tot, 1e-9):.2f})")
for c, v in sorted(W.items(), key=lambda x: -x[1]):
    print(f"   world cell over it: {c:42s} {v:10.0f}" + (" km3" if c != 'nodes' else ' continental nodes refilled'))
print(f"merges: {M['merges']}; ledger merge {M['ledger merge']:.0f} km3 ({M['ledger merge']/yr:+.4f} km3/yr)")
for c in ('copied', 'stacked', 'seam and other', 'small before', 'duplicated', 'dropped'):
    print(f"   {c:20s} {M[c]:10.0f} km3")
print("   (ledger merge = copied + stacked + seam and other - small before; duplicated = written beyond small's own "
      "crust; dropped = small's crust nothing took)")
