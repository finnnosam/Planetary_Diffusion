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



def test_a_ragged_margin_keeps_its_continent_under_coverage():
    """Pass 142 (journal 199): a continent whose margin has one-node peninsulas over another plate's ocean. A cell
    partly under two plates goes to the plate covering most of it; a peninsula node covers about a third of its cell,
    so the ocean owns it. Before the fix those nodes were hidden and consumed as if subducted (the ledger's
    cont_subducted; -0.42 km^3/yr on the development seeds against -0.01 under 'nearest'); continent beats ocean, as in
    the overlap score, so they stay on their plate. 'nearest' keeps them by the contest."""
    g = CubeSphere(64)
    side = g.xyz@AXIS >= 0
    nbr = np.where(g.nbr >= 0, g.nbr, 0)
    edge = ~side & (side[nbr] & (g.nbr >= 0)).any(1)                  # ocean-side nodes along the boundary
    poke = edge & (np.random.default_rng(0).random(g.size) < .3)      # the continent's one-node peninsulas
    h = np.sqrt(g.area.mean())
    for rule in ('nearest', 'coverage'):
        for speed in (0., .2):                                         # static, and converging on half the boundary
            sim = PlateSim(g, seed=3, params={'claim_rule': rule, 'mantle': False})
            sim.t = 0.
            sim.plates = []
            for k, m in enumerate((side | poke, ~side)):
                pl = Plate(100+k, g.size, AXIS, 0.)
                pl.mask = m.copy(); pl.cont = m.copy() if k == 0 else np.zeros(g.size, bool)
                pl.thick[:] = 35e3 if k == 0 else 7e3; pl.born[:] = -100.; pl.therm[:] = -100.
                sim.plates.append(pl)
            sim.polarity = {}
            sim.compose_from_plates()
            rots = [fields.rotation(POLE, speed*h/g.radius), fields.rotation(POLE, -speed*h/g.radius)]
            c0 = sim.ledger.get('cont_subducted', 0.)
            for _ in range(8):
                sim._forward_cache = {}
                for pl, R in zip(sim.plates, rots):
                    pl.Q = R@pl.Q
                sim.t += 1.
                idx, claimed = sim._claims()
                sim._world_from(idx, claimed, record=True)
                z = np.zeros(g.size)
                sim._update_rasters(z, idx, z.copy(), z.copy())
            assert sim.ledger.get('cont_subducted', 0.)-c0 == 0., (rule, speed)


def test_refills_take_their_crust_from_their_source_under_coverage(monkeypatch):
    """Pass 143 (journal 200): a continent with one-node holes in its raster. Under 'coverage' the plate owns those cells
    already (a cell it covers more than half of reads a neighbouring node), and plate_holes' refill copied the whole
    column of a neighbour: crust made (+0.33 km^3/yr on seed 1001, and merges' seam fill +0.36). The refill now spreads
    its source's column over both nodes: the continent's volume is unchanged. (Under 'nearest' such cells are
    unclaimed and open as new ocean; its default path is unchanged.)"""
    import planet_tectonics.composition as C
    g = CubeSphere(64)
    side = g.xyz@AXIS >= 0
    nbr = np.where(g.nbr >= 0, g.nbr, 0)
    inner = side & (side[nbr] & (g.nbr >= 0)).all(1) & (side[nbr[nbr]].all((1, 2)))
    rng = np.random.default_rng(1)
    holes = inner & (rng.random(g.size) < .03)
    holes &= ~(holes[nbr] & (g.nbr >= 0)).any(1)                       # isolated: every neighbour stays set
    assert holes.sum() > 20
    out = {}
    keep = C.spread_columns
    for rule in ('copy', 'coverage'):                                   # 'copy': the refill before the fix
        monkeypatch.setattr(C, 'spread_columns', keep if rule == 'coverage' else (lambda *a, **k: None))
        sim = PlateSim(g, seed=3, params={'claim_rule': 'coverage', 'mantle': False})
        sim.t = 0.
        sim.plates = []
        for k, m in enumerate((side & ~holes, ~side)):
            pl = Plate(100+k, g.size, AXIS, 0.)
            pl.mask = m.copy(); pl.cont = m.copy() if k == 0 else np.zeros(g.size, bool)
            pl.thick[:] = 35e3 if k == 0 else 7e3; pl.born[:] = -100.; pl.therm[:] = -100.
            sim.plates.append(pl)
        sim.polarity = {}
        sim.compose_from_plates()
        pl = sim.plates[0]
        v0 = float((pl.thick.astype(np.float64)*g.area*(pl.mask & pl.cont)).sum())
        h0 = sim.ledger.get('holes', 0.)
        sim._forward_cache = {}
        sim.t += 1.
        idx, claimed = sim._claims()
        sim._world_from(idx, claimed, record=True)
        z = np.zeros(g.size)
        sim._update_rasters(z, idx, z.copy(), z.copy())
        v1 = float((pl.thick.astype(np.float64)*g.area*(pl.mask & pl.cont)).sum())
        assert pl.mask[holes].all() and pl.cont[holes].all(), rule       # the raster's holes are refilled
        out[rule] = (v1-v0, sim.ledger.get('holes', 0.)-h0, v0)
    made = float((35e3*g.area[holes]).sum())
    assert abs(out['copy'][0]-made) < 1e-4*out['copy'][2]              # the copy: crust made
    assert abs(out['coverage'][0]) < 1e-6*out['coverage'][2]           # 'coverage': spread, none made
    assert abs(out['coverage'][1]) < 1e-6*out['coverage'][2]           # and the ledger books none


def test_spread_columns_conserves_continental_volume_and_copies_ocean():
    from planet_tectonics.graphops import spread_columns
    n = 8
    area = np.array([1., 2., 1., 1., 3., 1., 1., 1.])
    pl = Plate(1, n, AXIS, 0.)
    pl.mask[:] = True
    pl.cont[:] = [True, True, False, True, True, True, False, False]
    pl.thick[:] = [30e3, 40e3, 7e3, 0., 0., 0., 0., 0.]
    pl.sed[:] = [1e3, 0., 0., 0., 0., 0., 0., 0.]
    src = np.array([0, 0, 1, 2]); dst = np.array([3, 4, 5, 6])
    pl.cont[dst] = pl.cont[src]
    pl.thick[dst] = pl.thick[src]; pl.sed[dst] = pl.sed[src]
    v0 = 30e3*1.+40e3*2.; s0 = 1e3
    spread_columns(pl, dst, src, area)
    c = pl.cont
    assert np.isclose((pl.thick*area*c).sum(), v0) and np.isclose((pl.sed*area*c).sum(), s0)
    assert np.allclose(pl.thick[[0, 3, 4]], 30e3/5.) and np.allclose(pl.thick[[1, 5]], 40e3*2./3.)
    assert pl.thick[2] == 7e3 and pl.thick[6] == 7e3                   # an oceanic source is copied, not spread


def test_a_merge_moves_the_small_plates_crust_whole_under_coverage():
    """Pass 143 (journal 200): the weld reads small's raster at every big node over small's territory; with rotated
    grids some small nodes are read twice and some not at all, and the seam fill copied whole columns into big's empty
    nodes (on seed 1001's twelve merges under 'coverage': +0.36 km^3/yr). Under 'coverage' the merge now moves small's
    continental crust whole: the plates' continental volume is the same before and after."""
    out = {}
    for rule in ('nearest', 'coverage'):
        g = CubeSphere(64)
        # the 'nearest' case is the copying weld as built (merge_weld 'copy'; 'shares' is the default since pass 156)
        sim = PlateSim(g, seed=3, params={'claim_rule': rule, 'merge_weld': 'copy', 'mantle': False})
        sim.t = 0.
        side = g.xyz@AXIS >= -.3
        rng = np.random.default_rng(2)
        sim.plates = []
        for k, m in enumerate((side, ~side)):
            pl = Plate(100+k, g.size, AXIS, 0.)
            pl.mask = m.copy(); pl.cont = m.copy()
            pl.thick[:] = (30e3+10e3*rng.random(g.size)).astype(np.float32)
            pl.born[:] = -100.; pl.therm[:] = -100.
            sim.plates.append(pl)
        h = np.sqrt(g.area.mean())
        sim.plates[1].Q = fields.rotation(POLE, .37*h/g.radius)@fields.rotation(AXIS, .61*h/g.radius)
        sim.polarity = {}
        sim._forward_cache = {}
        sim.compose_from_plates()
        v0 = sim.continental_volume()
        sim.merge(*sim.plates)
        out[rule] = (sim.continental_volume()-v0)/v0

    assert abs(out['coverage']) < 1e-6, out
    assert abs(out['nearest']) > 1e-4, out                             # the copying weld is not conservative


def test_merge_weld_shares_conserves_under_nearest():
    """Pass 156 (journal 215): under the default claim rule the weld copied each big node's nearest small node, so a
    merge made or lost the small plate's crust (seed 1001: +6.3% at -21 Myr, -3.5% at -24 Myr), and small's hidden
    nodes the weld had read were carried again. merge_weld 'shares' uses pass 143's conservative weld under 'nearest'
    too: crust, sediment and lithified sediment are the same before and after, with an overlap band of small's crust
    hidden under big (carried by merge_hidden 'stack')."""
    out = {}
    for weld in ('copy', 'shares'):
        g = CubeSphere(64)
        sim = PlateSim(g, seed=3, params={'claim_rule': 'nearest', 'merge_weld': weld, 'mantle': False})
        sim.t = 0.
        rng = np.random.default_rng(2)
        sim.plates = []
        for k, m in enumerate((g.xyz@AXIS >= -.3, g.xyz@AXIS < -.1)):     # a band -0.3 ... -0.1 on both plates
            pl = Plate(100+k, g.size, AXIS, 0.)
            pl.mask = m.copy(); pl.cont = m.copy()
            pl.thick[:] = (30e3+10e3*rng.random(g.size)).astype(np.float32)
            pl.sed[:] = (2e3*rng.random(g.size)).astype(np.float32)
            pl.rock[:] = (pl.sed*rng.random(g.size)).astype(np.float32)
            pl.born[:] = -100.; pl.therm[:] = -100.
            sim.plates.append(pl)
        h = np.sqrt(g.area.mean())
        sim.plates[1].Q = fields.rotation(POLE, .37*h/g.radius)@fields.rotation(AXIS, .61*h/g.radius)
        sim.polarity = {}
        sim._forward_cache = {}
        sim.compose_from_plates()
        small = sim.plates[1]
        hidden = small.mask & (sim.owner[sim._forward_nodes(small)] != small.id)
        assert hidden.sum() > 50                                          # the case has hidden crust to carry
        vol = lambda f: sum(float((g.area*getattr(q, f).astype(np.float64)*(q.mask & q.cont)).sum()) for q in sim.plates)
        v0 = {f: vol(f) for f in ('thick', 'sed', 'rock')}
        big = max(sim.plates, key=lambda q: (sim.owner == q.id).sum())
        sim.merge(big, small)
        out[weld] = {f: (vol(f)-v0[f])/v0[f] for f in v0}

    assert all(abs(v) < 1e-6 for v in out['shares'].values()), out
    assert any(abs(v) > 1e-4 for v in out['copy'].values()), out          # as built, not conservative

def _last_island(destination, *, reader=False, legacy=False):
    """Two rotated continental cells land in one pixel, neither picked up by its backward read."""
    g, sim = _two_plates(32, 'nearest')
    sim.t, sim.events = -3., []
    sim.area_ledger, sim.ledger, sim.sed_ledger = {}, {}, {'merge': 0.}
    if legacy:
        sim.carry_unread = False
    big, small = sim.plates
    small.Q = fields.rotation(AXIS, .61)
    forward = sim._forward_nodes(small)
    backward = fields.nearest_nodes(g, g.xyz@small.Q)
    missed = backward[forward] != np.arange(g.size)
    dst = np.bincount(forward[missed]).argmax()
    donors = np.flatnonzero(missed & (forward == dst))
    src = backward[dst]
    assert len(donors) == 2 and g.area[dst] > g.area[donors].max()
    sim.owner = np.full(g.size, big.id)
    sim.owner[dst] = small.id
    big.mask[:] = True
    big.mask[dst] = destination != 'empty'
    big.thick[:] = 7000.
    big.cont[dst] = destination == 'continent'
    if big.cont[dst]:
        big.thick[dst] = 35000.
        big.arc_load[dst] = 75.
    small.mask[:] = False
    small.mask[src] = destination != 'empty'
    small.cont[src] = reader
    small.thick[src] = 20000. if reader else 7000.
    small.mask[donors] = small.cont[donors] = True
    small.thick[donors] = [14000., 19000.]
    small.sed[donors] = [700., 200.]
    small.rock[donors] = [300., 10.]
    small.cold[donors] = [100., 500.]
    small.arc_load[donors] = [110., 80.]
    small.therm[donors] = [-5., -8.]
    small_area = g.area[small.mask & small.cont].sum()
    before = {}
    for name in ('thick', 'sed', 'rock', 'cold'):
        before[name] = sum((g.area*(pl.mask & pl.cont))@getattr(pl, name) for pl in sim.plates)
    sim.merge(big, small)
    assert sim.plates == [big] and (sim.owner == big.id).all()
    if legacy and not reader:
        assert not big.cont[dst]
        np.testing.assert_allclose(sim.ledger['merge'], -before['thick'], rtol=1.e-6)
        return
    assert big.mask[dst] and big.cont[dst] and big.cont.sum() == 1
    assert sim.events[-1].get('unread_carried', 0) == (0 if reader else len(donors))
    for name, v in before.items():
        np.testing.assert_allclose(getattr(big, name)[dst]*g.area[dst], v, rtol=1.e-6)
    for table, name in ((sim.ledger, 'thick'), (sim.sed_ledger, 'sed')):
        assert abs(table['merge']) <= before[name]*1.e-6
    if not reader:
        gained = g.area[dst] if destination != 'continent' else 0.
        np.testing.assert_allclose(sim.area_ledger['merge'], gained-small_area)
        # Only the top layer keeps the surface load and thermal record.
        if destination == 'continent':
            assert big.arc_load[dst] == 75.
        else:
            assert big.therm[dst] == -5.
            np.testing.assert_allclose(big.arc_load[dst], 110.*g.area[donors[0]]/g.area[dst], rtol=1.e-6)
    return big


def test_merge_preserves_unread_last_island_on_the_successor():
    _last_island('ocean', legacy=True)
    for destination in ('empty', 'ocean', 'continent'):
        _last_island(destination)


def test_merge_keeps_the_existing_distribution_with_a_continental_reader():
    prior = _last_island('ocean', reader=True, legacy=True)
    current = _last_island('ocean', reader=True)
    for key in ('thick', 'sed', 'rock', 'cold', 'arc_load', 'mask', 'cont'):
        np.testing.assert_array_equal(getattr(prior, key), getattr(current, key))


def test_ocean_hole_uses_existing_floor_only_when_unclaimed():
    g, sim = _two_plates(32, 'nearest')
    sim.p['claim_rule'] = 'virtual'
    a, b = sim.plates
    i = np.flatnonzero(a.mask & a.mask[g.nbr].all(1))[0]
    a.mask[i] = False
    idx, claims = sim._claims()
    assert claims[:, i].tolist() == [True, False]
    assert idx[0, i] in g.nbr[i] and a.mask[idx[0, i]] and not a.mask[i]
    b.mask[i] = True
    _, claims = sim._claims()
    assert claims[:, i].tolist() == [False, True]
    b.mask[i] = False
    a.mask[idx[0, i]] = False
    assert not sim._claims()[1][:, i].any()


def test_ocean_rasters_only_grow_over_opening():
    g = CubeSphere(48)
    s = PlateSim(g, seed=1001, params={'mantle': False, 'claim_rule': 'virtual'})
    s.t = 0.
    side = g.xyz@AXIS >= 0
    s.plates = [Plate(k, g.size, AXIS, 0.) for k in range(2)]
    for pl, m in zip(s.plates, (side, ~side)):
        pl.mask = m.copy()
        pl.thick[:] = s.p['ocean_thick_m']
        pl.born[:] = -100.
    s.polarity = {}
    for rigid in (True, False):
        s._forward_cache = {}
        angle = 3*np.sqrt(g.area.mean())/g.radius
        for pl, sign in zip(s.plates, (1, -1)):
            pl.Q = fields.rotation(AXIS, .37) if rigid else fields.rotation(POLE, sign*angle)
        idx, claims = s._claims()
        s._world_from(idx, claims)
        before = [pl.mask.copy() for pl in s.plates]
        assert bool(s.new_crust.any()) != rigid
        z = np.zeros(g.size)
        s._update_rasters(z, idx, z.copy(), z.copy())
        added = 0
        for pl, mask in zip(s.plates, before):
            fresh = pl.mask & ~mask
            assert s.new_crust[s._forward_nodes(pl)[fresh]].all()
            assert (pl.born[fresh] == s.t).all()
            assert (pl.born[mask] == -100.).all()
            added += fresh.sum()
        assert bool(added) != rigid


def test_advected_read_requires_real_ocean_reaching_the_gap():
    from planet_tectonics.composition import _read_ocean_holes

    g, sim = _two_plates(32, 'nearest')
    p = sim.plates[0]
    p.id = 17
    p.speed = 40.
    target = 200
    donor = g.nbr[target, 0]
    p.mask[:] = False
    p.mask[donor] = True
    # Only the preceding world point belongs to this grid's motion domain.
    rot = fields.rotation(p.axis, p.speed*1.e4/g.radius)
    prev = fields.nearest_nodes(g, g.xyz[[target]]@rot)[0]
    assert prev != target
    prior = np.full(g.size, -1)
    sea = np.ones(g.size, bool)

    def read():
        idx = np.arange(g.size)[None, :]
        claimed = p.mask[None, :].copy()
        _read_ocean_holes(g, [p], idx, claimed, motion=(prior, {17: 9}, sea, 1.))
        if claimed[0, target]:
            assert idx[0, target] == donor
        assert not p.mask[target]
        return claimed[0, target]

    assert not read()
    prior[prev] = 9
    assert read()
    p.under[donor] = 1
    assert not read()
    p.under[donor] = 0
    sea[prev] = False
    assert not read()
    sea[prev] = True
    p.cont[donor] = True
    assert not read()
