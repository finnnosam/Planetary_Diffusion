"""Pass 144 (journal 201) Q2: a full run (default params, claim_rule from the command line) with every writer of
oceanic deficit booked (deficit: (7 km - thickness) x area over oceanic nodes under 7 km, km^3). Per step: the world's
deficit (ocean_thin_net.py reads it on snapshots; here every step), the booked subaerial erosion of normal oceanic
crust, and the plates' deficit change split by writer: in the raster update, on nodes kept through it (the return's
increments), on nodes plate_holes refills, on other new nodes, and on nodes removed; between updates (events, back-arc
strips). Prints the worst step and the cumulative writers at the end.
  python outputs/planet-calibration/precheck-p144-basement/deficit_run.py <seed> <rule> [t_end]"""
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


S = dict.fromkeys(('kept', 'holes', 'new nodes', 'removed', 'between updates'), 0.)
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
    for key, (pl, m0, d0) in before.items():
        d1 = dnode(pl)
        h = HOLES.get(key, np.zeros(g.size, bool))
        kept = m0 & pl.mask
        S['kept'] += float((d1-d0)[kept].sum())
        S['holes'] += float(d1[h & ~m0].sum())
        S['new nodes'] += float(d1[pl.mask & ~m0 & ~h].sum())
        S['removed'] -= float(d0[m0 & ~pl.mask].sum())
    last['p'] = pdef()
    return r


SUB = {'normal below sea': 0.}                     # erosion of normal oceanic crust under the sea (not in the veto)
kern = '_erode_column' if sim.p.get('kernel_units') == 'column' else '_erode'
orig_erode = getattr(sim, kern)


def erode(thick, *args, **kw):
    e0 = sim.erosion_totals.get('ocean_crust_eroded_subaerial_normal_m3', 0.)
    r = orig_erode(thick, *args, **kw)
    cut = np.asarray(r[0])
    normal = ~sim.world['cont'] & (np.asarray(thick) < T0+1000.)
    above = sim.erosion_totals.get('ocean_crust_eroded_subaerial_normal_m3', 0.)-e0
    SUB['normal below sea'] += -(float((np.minimum(cut, 0)*a)[normal].sum())-above)/1e9
    return r


setattr(sim, kern, erode)
C.plate_holes = holes
sim._update_rasters = update
worst = (0., None, 0.)
while sim.t < t_end-1e-6:
    sim.step()
    w = sim.world
    oc = ~w['cont']
    dw = float((np.clip(T0-w['thick'][oc], 0, None)*a[oc]).sum())/1e9
    booked = -float(sim.erosion_totals.get('ocean_crust_eroded_subaerial_normal_m3', 0.))/1e9
    if dw > worst[0]:
        worst = (dw, sim.t, booked)
        print(f"t {sim.t:+.0f}: world deficit {dw:.2f} km3, booked erosion so far {booked:.2f} (normal crust under the sea "
              f"{SUB['normal below sea']:.2f}); writers so far "
              + ", ".join(f"{k} {v:+.2f}" for k, v in S.items()), flush=True)
booked = -float(sim.erosion_totals.get('ocean_crust_eroded_subaerial_normal_m3', 0.))/1e9
print(f"seed {seed} {rule!r} to {sim.t:+.0f} Myr: worst world deficit {worst[0]:.2f} km3 at {worst[1]}, booked erosion "
      f"{booked:.2f} (by then {worst[2]:.2f}); unbooked by the veto's reading {max(worst[0]-booked, 0):.2f} km3; "
      f"normal oceanic crust eroded under the sea {SUB['normal below sea']:.2f} km3")
print("plates' deficit writers over the run (km3): " + ", ".join(f"{k} {v:+.2f}" for k, v in S.items()))
