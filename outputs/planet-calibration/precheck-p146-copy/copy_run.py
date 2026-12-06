"""Pass 146 (journal 203): which writer makes oceanic deficit no erosion booked. A full run (default params, claim_rule
from the command line), every step. Deficit: (7 km - thickness) x area over oceanic nodes under 7 km, km^3.
Writers into the plates, per raster update: new nodes beyond their world cell (per world cell, the deficit written into
every plate node over it this step minus the cell's own deficit, when positive), hole refills (all of it: the source
keeps its own), kept nodes' change (the return), nodes removed; and the plates' change between updates. Booked: the
erosion of normal oceanic crust above and under the sea (the basement veto's reading since pass 145).
  python outputs/planet-calibration/precheck-p146-copy/copy_run.py <seed> <rule> [t_end]"""
import glob
import sys

sys.path[:0] = glob.glob('packages/*/src')
import numpy as np

from planet_grid.sphere_graph import CubeSphere
import planet_tectonics.composition as C
from planet_tectonics.plates import PlateSim

seed, rule = int(sys.argv[1]), sys.argv[2]
t_end = float(sys.argv[3]) if len(sys.argv) > 3 else 0.
g = CubeSphere(217)
a = g.area
sim = PlateSim(g, seed=seed, t0=-250., params={'claim_rule': rule, 'threads': 2})
T0 = sim.p['ocean_thick_m']


def dnode(pl):
    return np.where(pl.mask & ~pl.cont, np.clip(T0-pl.thick, 0, None)*a, 0.)/1e9


def pdef():
    return sum(float(dnode(pl).sum()) for pl in sim.plates)


S = dict.fromkeys(('new nodes beyond their cell', 'new nodes, the cell own', 'holes', 'kept', 'removed',
                   'between updates'), 0.)
HOLES = {}
orig_holes = C.plate_holes


def holes(mask, nbr):
    h, s = orig_holes(mask, nbr)
    HOLES[id(mask)] = h.copy()
    return h, s


orig_update = sim._update_rasters
last = {'p': None}


def update(*args, **kw):
    if last['p'] is not None:
        S['between updates'] += pdef()-last['p']
    before = {id(pl.mask): (pl, pl.mask.copy(), dnode(pl)) for pl in sim.plates}
    HOLES.clear()
    r = orig_update(*args, **kw)
    w = sim.world
    written = np.zeros(g.size)
    for key, (pl, m0, d0) in before.items():
        d1 = dnode(pl)
        h = HOLES.get(key, np.zeros(g.size, bool))
        kept = m0 & pl.mask
        S['kept'] += float((d1-d0)[kept].sum())
        S['holes'] += float(d1[h & ~m0].sum())
        S['removed'] -= float(d0[m0 & ~pl.mask].sum())
        new = np.flatnonzero(pl.mask & ~m0 & ~h)
        if new.size:
            np.add.at(written, sim._forward_nodes(pl)[new], d1[new])
    cells = np.flatnonzero(written > 0)
    own = np.where(w['cont'][cells], 0., np.clip(T0-w['thick'][cells], 0, None)*a[cells]/1e9)
    S['new nodes beyond their cell'] += float(np.clip(written[cells]-own, 0, None).sum())
    S['new nodes, the cell own'] += float(np.minimum(written[cells], own).sum())
    last['p'] = pdef()
    return r


def booked():
    e = sim.erosion_totals
    return -float(e.get('ocean_crust_eroded_subaerial_normal_m3', 0.)+e.get('ocean_crust_eroded_submerged_normal_m3', 0.))/1e9


C.plate_holes = holes
sim._update_rasters = update
worst = (0., None, 0.)
while sim.t < t_end-1e-6:
    sim.step()
    w = sim.world
    oc = ~w['cont']
    dw = float((np.clip(T0-w['thick'][oc], 0, None)*a[oc]).sum())/1e9
    if dw > worst[0]:
        worst = (dw, sim.t, booked())
b = booked()
print(f"seed {seed} {rule!r} to {sim.t:+.0f} Myr: worst world deficit {worst[0]:.2f} km3 at {worst[1]}, booked erosion of "
      f"normal oceanic crust {b:.2f} (by then {worst[2]:.2f}); excess over booked {max(worst[0]-b, 0):.2f} km3")
print("writers over the run (km3): " + ", ".join(f"{k} {v:+.2f}" for k, v in S.items()))
