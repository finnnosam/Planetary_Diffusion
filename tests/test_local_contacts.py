"""Simulated contacts need no reconstruction, prescribed domains or external line types."""
from types import SimpleNamespace

import numpy as np
import pytest

from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.contacts import LocalContacts
from planet_tectonics.plate import Plate
from planet_tectonics.plates import PARAMS, PlateSim
from scripts import earth_forced, earth_motion


@pytest.fixture
def contact():
    g = CubeSphere(24)
    # At +X the southern plate advances northward across the equator.
    a, b = Plate(7, g.size, [0, -1, 0], 6.), Plate(2, g.size, [0, 0, 1], 0.)
    owner = np.where(g.xyz[:, 2] < 0, a.id, b.id)
    i = np.argmax(np.where(owner == a.id, g.xyz[:, 0], -np.inf))
    previous = (np.array([i]), np.array([1]), np.array([b.id]),
                np.array([.06]), np.array([[0., 0., 1.]]))
    sim = SimpleNamespace(g=g, plates=[a, b], p=PARAMS, owner=owner, _slab_front=previous,
                          world=dict(cont=np.zeros(g.size, bool), born=np.zeros(g.size)))
    return sim, i


def test_local_successor_is_limited_to_the_continuing_trench(contact):
    sim, i = contact
    c = LocalContacts(sim)
    assert c.stats['inherited_edges'] > 0
    far = np.argmin(sim.g.xyz @ sim.g.xyz[i])
    np.testing.assert_array_equal(c.upper([i, far], 7, 2), [2, -1])
    assert c.upper([i], 7, 3)[0] == -1
    # New incoming crust would win the fallback vote. The local upper side stays.
    assert not c.vote([i], 7, 2, True)[0][0]


@pytest.mark.parametrize('change', ['opening', 'still', 'shear', 'both', 'normal', 'continental', 'fresh'])
def test_local_evidence_can_expire(contact, change):
    sim, i = contact
    a = sim.plates[0]
    if change == 'opening':
        a.axis *= -1
    if change == 'still':
        a.speed = 0
    if change == 'shear':
        a.axis[:] = (0, 0, 1)
    if change == 'both':
        sim._slab_front[2][0] = 3
    if change == 'normal':
        sim._slab_front[4][:] *= -1
    if change == 'continental':
        sim.world['cont'][:] = sim.owner == 7
    if change == 'fresh':
        del sim._slab_front
    c = LocalContacts(sim)
    assert c.upper([i], 7, 2)[0] == -1
    if change in ('still', 'shear'):
        assert bool(c.segments) == (change == 'shear')


def test_shared_launch_policy():
    p = earth_motion.motion_parameters('claim_rule=local')
    assert p['claim_rule'] == 'local'
    assert earth_forced.resolve_contacts(p, True, True, None, 'raster') == 'incoming'
    with pytest.raises(ValueError, match='simulated or prescribed'):
        earth_forced.resolve_contacts(p, True, True, None, 'junction')


@pytest.mark.skipif(not (DATA/'mantle/visc.sh08').exists(), reason='viscosity profile missing')
@pytest.mark.parametrize('mantle', [True, False])
def test_generated_contacts_without_physical_deposits(monkeypatch, mantle):
    sim = PlateSim(CubeSphere(32), seed=3, params=dict(threads=1, claim_rule='local', mantle=mantle))
    if mantle:
        # Measured flow already deposits once per step via Mantle.subduct.
        from unittest.mock import Mock
        record = sim.mantle.flow.record
        monkeypatch.setattr(record, 'deposit', Mock(wraps=record.deposit))
    keys = set(sim.state())
    for _ in range(5):
        sim.step()
        assert not hasattr(sim, '_contacts')
        assert set(sim.state()) == keys
        c = sim.ocean_coverage
        assert np.isclose(c['world_m2'], c['exposed_m2']+c['missing_m2'])
    assert sim._slab_pending is not None and sim.contact_stats['inherited_edges']
    assert not hasattr(sim, 'slab_supply')
    if mantle:
        assert record.deposited_kg > 0 and record.deposit.call_count == 5
    # Splitting keeps the exact frame and material address, even if a
    # seam had multiple readers on the moving part.
    pl = max(sim.plates, key=lambda p: (sim.owner == p.id).sum())
    w = sim._forward_nodes(pl)
    part = (sim.owner == pl.id) & pl.mask[w]
    lab = np.flatnonzero(pl.mask & part[w])
    part[:] = False
    part[w[lab[:10]]] = True
    sim._seam_reads = {pl.id: (w[lab[:2]], lab[:2])}
    new = sim.split(pl, part, 0., 'detach')
    np.testing.assert_array_equal(sim._seam_reads[new.id][1], lab[:2])
    assert not len(sim._seam_reads[pl.id][0])


def test_transport_identifies_stationary_upper_after_incoming_change(contact):
    from planet_grid.fields import rotation
    from planet_tectonics.contacts import transported_edges

    sim, i = contact
    g = sim.g
    h = np.sqrt(g.area.mean())/g.radius
    normal = np.zeros_like(g.xyz)
    normal[i, 2] = 1.
    cells = np.array([i])
    old = sim.owner.copy()
    old[i] = 1
    other = np.full(g.size, 2)
    forward = rotation(np.array([0., -1., 0.]), 3*h)
    still = np.eye(3)
    now = {7: forward, 2: still}

    def observed(first, second):
        tracks, _, _ = transported_edges(g, cells, old, other, normal, {1: first, 2: second}, {}, h)
        _, found, winner = transported_edges(g, cells, sim.owner, other, normal, now, tracks, h)
        return list(zip(found, winner))

    assert observed(forward, still) == [(i, 2)]
    assert observed(still, still) == []       # both can account for it
    assert observed(forward, forward) == []   # neither can
    assert observed(still, forward) == []     # the only match is retired


def test_material_motion_requires_a_unique_supported_flank(contact):
    sim, _ = contact
    g = sim.g
    i = g.xyz[:, 2].argmin()
    sim.owner[i] = 2                    # isolated grid-2 claim inside 7
    c = LocalContacts(sim)
    claimed = np.zeros((2, g.size), bool)
    claimed[:, i] = True
    cont = np.zeros_like(claimed)

    def winner():
        top = np.ones(g.size, int)
        c.retain(sim, claimed, cont, claimed.sum(0), top)
        return top[i]

    assert winner() == 0
    claimed[0, i] = False
    assert winner() == 1               # only one claim
    claimed[0, i] = True
    cont[1, i] = True
    assert winner() == 1               # continental cover
    cont[1, i] = False
    sim._departure_domains = (sim.owner, c.rotations, c.aliases)
    assert winner() == 1               # kinematic partition independent of material
    del sim._departure_domains
    nb = g.nbr[i]
    valid = nb[nb >= 0]
    sim.owner[valid[:len(valid)//2]] = 2
    assert winner() == 1               # inconclusive support retains the vote
