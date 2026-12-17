"""Prescribed contacts. No reconstruction files or reference polarities required."""
from types import SimpleNamespace
import sys

import numpy as np
import pytest

from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.composition import CompositionMixin
from planet_tectonics.ocean_area import represented_reads
from planet_tectonics.params import RIDGE, SUBDUCTION
from scripts import earth_contacts as contacts
from scripts import earth_forced, earth_motion


@pytest.fixture
def grid():
    return CubeSphere(16)


@pytest.fixture
def points(monkeypatch):
    # Degenerate reference curves are enough to test inverse transport.
    geometry = SimpleNamespace(distance=lambda point, curve: np.linalg.norm(point-curve))
    monkeypatch.setitem(sys.modules, 'pygplates',
                        SimpleNamespace(PointOnSphere=lambda *xyz: np.array(xyz), GeometryOnSphere=geometry))


def test_attachment_needs_exactly_one_motion(points):
    point = np.array([[1., 0., 0.]])
    r = rotation(np.array([0., 0., 1.]), .2)
    assert contacts.attachment(point, [point[0]@r], (r, r.T))[0] == 0
    assert contacts.attachment(point, [point[0]@r], (r.T, r))[0] == 1
    assert contacts.attachment(point, [point[0]@r], (r, r))[0] == -1
    assert contacts.attachment(point, [point[0]], (r, r.T))[0] == -1


def test_successor_uses_local_attachment_only(monkeypatch, points, grid):
    g = grid
    i = 0
    j = (g.xyz@g.xyz[i]).argmin()
    r = rotation(np.array([0., 0., 1.]), .1)
    kind = 'gpml:SubductionZone'
    # The old incoming plate retired. The same upper side still takes
    # this segment from one date to the next. The far segment is new.
    before = [(kind, 'arc', (11, 33), g.xyz[[i]]@r, g.xyz[i]@r)]
    after = [(kind, 'arc', (11, 22), g.xyz[[i]], None),
             (kind, 'other', (11, 22), g.xyz[[j]], None)]
    monkeypatch.setattr(contacts, 'lines', lambda t, h: before if t == 7 else after)
    sim = SimpleNamespace(g=g, plates=[SimpleNamespace(id=k) for k in (3, 2)])
    c = contacts.Contacts(sim, 7, {11: 1, 22: 2}, {1: r, 2: r.T}, None, {3: 1}, 'trench')
    np.testing.assert_array_equal(c.upper([i, j], 2, 3), [1, -1])
    assert c.upper([i], 3, 4)[0] == -1
    sim._contacts = c
    claims = np.zeros((2, g.size), bool)
    claims[:, [i, j]] = True
    age = np.zeros_like(claims, float)
    age[0] = 80.
    top = CompositionMixin._ocean_polarity(sim, claims, np.zeros_like(claims),
                                            age, claims.sum(0), np.ones(g.size, int))
    assert (top[i], top[j]) == (0, 1)
    assert sim.polarity[(3, 2)] == 2
    assert c.stats['attached_overlaps'] == 1


def test_trench_direction_cannot_create_closure_or_override_continents(grid):
    g = grid
    c = object.__new__(contacts.Contacts)
    c.g, c.aliases, c.stats = g, {}, dict(attached_edges=0)
    c.front = {(1, 2): np.array([[*g.xyz[0], 2, .1]])}
    sim = SimpleNamespace(world={'cont': np.zeros(g.size, bool)}, owner=np.full(g.size, 2),
                          b_other=np.full(g.size, -1), conv_rate=np.zeros(g.size),
                          btype=np.full(g.size, SUBDUCTION), trench=np.zeros(g.size, bool))
    sim.owner[0] = 1
    sim.b_other[0] = 2
    for speed, kind, other, continent in [(0., SUBDUCTION, 2, False), (-1., SUBDUCTION, 2, False),
                                            (1., RIDGE, 2, False), (1., SUBDUCTION, 3, False),
                                            (1., SUBDUCTION, 2, True), (1., SUBDUCTION, 2, False)]:
        sim.b_other[0], sim.conv_rate[0], sim.btype[0] = other, speed, kind
        sim.world['cont'][1:] = continent
        c.orient(sim)
        assert sim.trench[0] == (speed > 0 and kind == SUBDUCTION and other == 2 and not continent)
    assert c.stats['attached_edges'] == 1


def test_transform_seam_uses_only_exposed_ocean_and_survives_transition(monkeypatch, grid):
    g = grid
    i = 1
    donor = g.nbr[i, 0]
    assert donor >= 0
    plate = SimpleNamespace(id=1, Q=np.eye(3), mask=np.arange(g.size) == donor,
                            under=np.zeros(g.size, int), cont=np.zeros(g.size, bool))
    sim = SimpleNamespace(g=g, world={'cont': np.zeros(g.size, bool)}, plates=[plate])
    motion = {1: np.eye(3), 2: rotation(np.array([0., 0., 1.]), .2)}
    departure = np.ones(g.size, int)
    line = ('gpml:Transform', 'a', (11, 22), g.xyz[[i]], None)
    ridge = ('gpml:MidOceanRidge', 'b', (11, 22), g.xyz[[i]], None)
    trench = ('gpml:SubductionZone', 'c', (11, 22), g.xyz[[i]], None)

    def read(*lines):
        monkeypatch.setattr(contacts, 'lines', lambda t, h: lines)
        c = contacts.Contacts(sim, 9, {11: 1, 22: 2}, motion, departure, {}, 'transform')
        claims = np.ones((1, g.size), bool)
        claims[0, i] = False
        idx = np.arange(g.size)[None, :]
        c.cover(sim, idx, claims)
        assert not plate.mask[i] and plate.mask.sum() == 1
        assert c.stats['transform_reads'] == int(claims[0, i])
        return idx[0, i]

    assert read(trench) == i
    assert read(line, ridge) == i
    departure[i] = 3
    assert read(line) == i
    departure[i] = 1
    plate.cont[donor] = True
    assert read(line) == i
    plate.cont[donor] = False
    plate.under[donor] = 1
    assert read(line) == i
    plate.under[donor] = 0
    assert read(line) == donor
    assert read(trench) == donor
    assert read() == i
    assert read(trench) == i


def test_seam_footprint_tracks_transfers_without_duplicate_area():
    reads = {1: (np.array([0, 1, 2, 3]), np.array([7, 7, 9, 5]))}
    contacts.transfer_reads(reads, 1, np.array([9, 7]), 2, np.array([8, 6]))
    parts = [(SimpleNamespace(id=1), np.array([5])), (SimpleNamespace(id=2), np.array([6]))]
    # Site 8 was subsequently buried, so cell 2 returns to the ordinary partition.
    area = np.array([2., 4., 6., 8.])
    credit, rest = represented_reads(parts, reads, area, np.ones(4, bool))
    np.testing.assert_array_equal(credit, [8., 6.])
    np.testing.assert_array_equal(rest, [False, False, True, False])
    assert credit.sum()+area[rest].sum() == area.sum()


def test_contact_policy_requires_incoming():
    sim = SimpleNamespace(p=earth_motion.motion_parameters(None))
    with pytest.raises(ValueError, match='incoming'):
        earth_forced.configure_motion(sim, crossing_rule='material', contact_rule='geometry')
    earth_forced.configure_motion(sim, contact_rule='geometry')
    assert sim.contact_rule == 'geometry' and sim.crossing_rule == 'incoming'
    with pytest.raises(ValueError, match='contact rule'):
        earth_motion.coverage([{}]*12+[dict(contact_rule='geometry')])


@pytest.mark.parametrize('options', [['--no-advect-domains'], ['--weld-continents'],
                                     ['--report', 'prior'], ['--crossing-rule', 'material']])
def test_launcher_rejects_incompatible_histories(monkeypatch, options):
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--contact-rule', 'geometry', *options])
    with pytest.raises(SystemExit):
        earth_motion.main()


@pytest.mark.parametrize('case', ['closing', 'opening', 'stopped', 'third', 'continent', 'lost cover',
                                  'born', 'unmatched', 'old', 'no area', 'exposed', 'opposite attachment'])
def test_continuing_burial_requires_same_material_cover_and_motion(grid, monkeypatch, case):
    g = grid
    i = 3
    def plate(pid, velocity):
        return SimpleNamespace(id=pid, Q=np.eye(3), mask=np.ones(g.size, bool), cont=np.zeros(g.size, bool),
                               born=np.full(g.size, -12.), under=np.ones(g.size, int), ocean_m2=g.area.copy(),
                               omega=lambda radius: velocity)

    spin = np.array([0., 0., 1.])
    velocity = -spin if case == 'opening' else np.zeros(3) if case == 'stopped' else spin
    a, b, other = plate(1, velocity), plate(2, np.zeros(3)), plate(3, np.zeros(3))
    if case == 'old':
        a.under[i] = 4
    if case == 'exposed':
        a.under[i] = 0
    if case == 'born':
        a.born[i] = -11.
    if case == 'no area':
        a.ocean_m2[i] = 0.
    pending = np.array([g.size+i]), np.array([-12.]), None, None, np.cross(spin, g.xyz[[i]])
    sim = SimpleNamespace(plates=[a, b, other], g=g, owner=np.full(g.size, 2), p={'hidden_steps': 3},
                          _slab_pending=None if case == 'unmatched' else pending,
                          _forward_nodes=lambda _: np.arange(g.size))
    monkeypatch.setattr(contacts, 'lines', lambda t, h: [])
    c = contacts.Contacts(sim, 7, {}, {}, None, {}, 'continuity')
    claim = np.zeros((3, g.size), bool)
    claim[:2, i] = True
    if case == 'third':
        claim[2, i] = True
    if case == 'lost cover':
        claim[1:, i] = [False, True]
    if case == 'opposite attachment':
        c.front = {(1, 2): np.array([[*g.xyz[i], 1, .1]])}
    cont = np.zeros_like(claim)
    cont[1, i] = case == 'continent'
    top = np.zeros(g.size, int)
    c.retain(sim, claim, cont, claim.sum(0), top)
    assert top[i] == int(case == 'closing')
    assert c.stats['continued_burials'] == int(case == 'closing')


def test_attached_vote_breaks_only_tied_ocean_votes(grid, monkeypatch):
    monkeypatch.setattr(contacts, 'lines', lambda t, h: [])
    g = grid
    # Slot order gives 0 the three-way tie. The ordinary order is 0,1,2
    # by age, but the trench puts 2 above 0. At the second node a fourth
    # claimant wins all three comparisons and must keep that majority.
    sim = SimpleNamespace(g=g, plates=[SimpleNamespace(id=i) for i in range(4)])
    claims = np.zeros((4, g.size), bool)
    claims[:, :2] = True
    claims[3, 0] = False
    ages = np.broadcast_to(np.array([2., 3., 4., 1.])[:, None], claims.shape)
    for rule, winner in [('continuity', 0), ('junction', 2)]:
        c = contacts.Contacts(sim, 7, {}, {}, None, {}, rule)
        sim._contacts = c
        c.front = {(0, 2): np.array([[*g.xyz[0], 2, 1.]])}
        top = CompositionMixin._ocean_polarity(sim, claims, np.zeros_like(claims),
                                                ages, claims.sum(0), np.zeros(g.size, int))
        assert (top[0], top[1]) == (winner, 3)
