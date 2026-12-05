"""Pass 144 (journal 201) Q1: does an opening ridge multiply a thinning of its young ocean? Pass 140's two-plate opening
fixture (ocean only, zero increments) with every plate node within one node of the boundary thinned by 10 m before the
first step. Per case: the world's oceanic deficit (sum of (7 km - thickness) x area over oceanic nodes under 7 km, as
ocean_thin_net.py) at the start and the end, the plates' deficit, and the deficit written by plate_holes' refills and
by new nodes, over the steps.
  python outputs/planet-calibration/precheck-p144-basement/thin.py <rule> [steps] [speeds]"""
import glob
import sys

sys.path[:0] = glob.glob('packages/*/src')
import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
import planet_tectonics.composition as C
from planet_tectonics.plate import Plate
from planet_tectonics.sim import PlateSim

RULE = sys.argv[1]
steps = int(sys.argv[2]) if len(sys.argv) > 2 else 10
speeds = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else [1., 3., 5.]
AXES = ((0, 0, 1), (1, 2, 3), (2, -3, 1), (-3, 1, 4))
g = CubeSphere(217)
a = g.area
R = g.radius
base = PlateSim(g, seed=1, params={'claim_rule': RULE})
p = base.p
T0 = p['ocean_thick_m']
W = {'holes': 0., 'new nodes': 0.}
orig_holes = C.plate_holes


def deficit(T, m):
    return float((np.clip(T0-T[m], 0, None)*a[m]).sum())/1e9


def holes(mask, nbr):
    h, s = orig_holes(mask, nbr)
    pl = next((q for q in base.plates if q.mask is mask), None)
    if pl is not None and h.any():
        hh = np.flatnonzero(h)
        oc = ~pl.cont[s[hh]]
        W['holes'] += float((np.clip(T0-pl.thick[s[hh]][oc], 0, None)*a[hh][oc]).sum())/1e9
    return h, s


C.plate_holes = holes


def setup(axis):
    sim = base
    sim.t = 0.
    side = g.xyz@axis >= 0
    nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
    pls = []
    for k, m in enumerate((side, ~side)):
        pl = Plate(1000+k, g.size, axis, 0.)
        pl.mask = m.copy()
        pl.thick[:] = T0
        edge = m & (~m[nb]).any(1)
        pl.thick[edge] = T0-10.
        pl.born[:] = -100.
        pls.append(pl)
    sim.plates = pls
    sim.polarity = {}
    for att in ('consumed_pending', 'dock_pending', 'dock_area_pending'):
        if getattr(sim, att, None) is not None:
            setattr(sim, att, np.zeros(g.size))
    sim._forward_cache = {}
    sim.compose_from_plates()
    return sim


def step(sim, rots):
    sim._forward_cache = {}
    for pl, Rm in zip(sim.plates, rots):
        pl.Q = Rm@pl.Q
    sim.t += p['dt_myr']
    idx, claimed = sim._claims()
    sim._claim_idx = idx
    sim._world_from(idx, claimed, record=True)
    m0 = [pl.mask.copy() for pl in sim.plates]
    h0 = W['holes']
    z = np.zeros(g.size)
    sim._update_rasters(z, idx, z.copy(), z.copy())
    for m, pl in zip(m0, sim.plates):
        got = pl.mask & ~m & ~pl.cont
        W['new nodes'] += deficit(pl.thick, got)
    W['new nodes'] -= W['holes']-h0                     # added nodes minus the refills = new nodes
    sim.plates = [pl for pl in sim.plates if pl.mask.any()]


print(f"claim_rule {RULE!r}, {steps} steps of opening, boundary nodes thinned 10 m (deficits in km3)")
for raw in AXES:
    axis = np.array(raw, float)/np.linalg.norm(raw)
    e = np.cross(axis, [1., 0., 0.] if abs(axis[0]) < .9 else [0., 1., 0.])
    e /= np.linalg.norm(e)
    for v in speeds:
        th = v*1e-2*p['dt_myr']*1e6/R
        rots = [fields.rotation(e, th), fields.rotation(e, -th)]
        W['holes'] = W['new nodes'] = 0.
        sim = setup(axis)
        w = sim.world
        d0w = deficit(w['thick'], ~w['cont'])
        d0p = sum(deficit(pl.thick, pl.mask & ~pl.cont) for pl in sim.plates)
        for _ in range(steps):
            step(sim, rots)
        w = sim.world
        d1w = deficit(w['thick'], ~w['cont'])
        d1p = sum(deficit(pl.thick, pl.mask & ~pl.cont) for pl in sim.plates)
        print(f"{str(raw):11s} {v:3.0f} cm/yr: world {d0w:8.2f} -> {d1w:8.2f} ({(d1w/d0w-1)*100:+6.1f}%), plates {d0p:8.2f} -> "
              f"{d1p:8.2f} ({(d1p/d0p-1)*100:+6.1f}%); written by holes {W['holes']:7.2f}, by new nodes {W['new nodes']:7.2f}",
              flush=True)
