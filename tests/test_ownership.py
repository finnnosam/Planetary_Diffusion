"""Passes 140-141 (journals 197-198): which plates claim a world node. Two complementary hemispheres on an oblique
boundary: under pure shear (rotation about the boundary's pole) nearest-node claims alias into gaps and overlaps
(Codex finding 4); claim_rule 'coverage' (each plate's mask smoothed once in its own frame, sampled at the cell's nine
points; new crust only where more than half the cell is on no plate, contested only where more than half is under
two) tiles the sliding boundary exactly and still recovers the opening lune."""
import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import PARAMS
from planet_tectonics.plate import Plate
from planet_tectonics.sim import PlateSim

AXIS = np.array([1., 2., 3.])/np.sqrt(14.)
POLE = np.cross(AXIS, [1., 0., 0.])/np.linalg.norm(np.cross(AXIS, [1., 0., 0.]))   # a pole on the boundary


def _two_plates(n, rule):
    g = CubeSphere(n)
    sim = PlateSim.__new__(PlateSim)
    sim.g, sim.p = g, {**PARAMS, 'claim_rule': rule}
    side = g.xyz@AXIS >= 0
    sim.plates = []
    for k, m in enumerate((side, ~side)):
        pl = Plate(k, g.size, AXIS, 0.)
        pl.mask = m.copy()
        sim.plates.append(pl)
    return g, sim


def _claims_after(sim, axis, angle):
    sim.plates[0].Q = fields.rotation(axis, angle)
    sim.plates[1].Q = fields.rotation(axis, -angle)
    return sim._claims()


def test_nearest_claims_alias_under_shear_and_coverage_claims_do_not():
    for rule, clean in (('nearest', False), ('coverage', True)):
        g, sim = _two_plates(128, rule)
        h = np.sqrt(g.area.mean())
        bad = 0.
        for frac in (.2, .5, 1.3, 4.):                   # sub-cell and several-cell slides of each plate
            idx, claimed = _claims_after(sim, AXIS, frac*h/g.radius)
            n = claimed.sum(0)
            bad += g.area[(n == 0) | (n >= 2)].sum()
            if clean:
                for k, pl in enumerate(sim.plates):     # every claimed cell reads a node of its plate's mask
                    assert pl.mask[idx[k, claimed[k]]].all()
        if clean:
            assert bad == 0.
        else:
            assert bad > 100*h*h                         # the defect: gaps and overlaps of many cells


def test_coverage_claims_recover_the_opening_lune():
    g, sim = _two_plates(128, 'coverage')
    h = np.sqrt(g.area.mean())
    ang = 3*h/g.radius                                    # each plate turns three cells' worth about a boundary pole
    idx, claimed = _claims_after(sim, POLE, ang)
    n = claimed.sum(0)
    lune = 2*g.radius**2*(2*ang)
    gap = g.area[n == 0].sum()
    over = g.area[n >= 2].sum()
    assert .85*lune < gap < 1.1*lune                     # opening on half the boundary (lag below one cell)
    assert .85*lune < over < 1.1*lune                    # closing on the other half


def test_co_rotation_claims_nothing_twice_and_leaves_no_gap():
    for rule in ('nearest', 'coverage'):
        g, sim = _two_plates(128, rule)
        sim.plates[0].Q = sim.plates[1].Q = fields.rotation(AXIS, .37)
        idx, claimed = sim._claims()
        assert (claimed.sum(0) == 1).all()


def test_shear_between_continents_makes_no_ocean_under_coverage():
    """The model's own composition path (journal 197's continent.py): with continental crust on both sides, a few
    steps of pure shear turn continent into ocean under 'nearest' and leave it whole under 'coverage'."""
    out = {}
    for rule in ('nearest', 'coverage'):
        g = CubeSphere(64)
        sim = PlateSim(g, seed=3, params={'claim_rule': rule, 'mantle': False})
        sim.t = 0.
        side = g.xyz@AXIS >= 0
        sim.plates = []
        for k, m in enumerate((side, ~side)):
            pl = Plate(100+k, g.size, AXIS, 0.)
            pl.mask = m.copy(); pl.cont = m.copy()
            pl.thick[:] = 35e3; pl.born[:] = -100.; pl.therm[:] = -100.
            sim.plates.append(pl)
        sim.polarity = {}
        sim.compose_from_plates()
        h = np.sqrt(g.area.mean())
        rots = [fields.rotation(AXIS, .4*h/g.radius), fields.rotation(AXIS, -.4*h/g.radius)]
        v0 = sum(float((pl.thick*g.area*pl.mask).sum()) for pl in sim.plates)
        ocean = 0.
        for _ in range(6):
            sim._forward_cache = {}
            for pl, R in zip(sim.plates, rots):
                pl.Q = R@pl.Q
            sim.t += 1.
            idx, claimed = sim._claims()
            sim._world_from(idx, claimed, record=True)
            ocean = max(ocean, float(g.area[~sim.world['cont']].sum()))
            z = np.zeros(g.size)
            sim._update_rasters(z, idx, z.copy(), z.copy())
        v1 = sum(float((pl.thick*g.area*pl.mask).sum()) for pl in sim.plates)
        out[rule] = (ocean, v1-v0)
    assert out['nearest'][0] > 0.                        # the defect, on this grid too
    assert out['coverage'][0] == 0. and out['coverage'][1] == 0.
