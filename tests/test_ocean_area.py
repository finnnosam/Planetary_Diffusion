"""Represented surface at the last exposed step of a material column."""
import numpy as np
import pytest

from planet_grid import fields
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import ocean_area
from planet_tectonics.plate import Plate
from planet_tectonics.plates import PlateSim


def _surface():
    g = CubeSphere(24)
    s = PlateSim.__new__(PlateSim)
    p = Plate(4, g.size, [0., 0., 1.], 0.)
    s.g, s.plates, s.world = g, [p], {'cont': np.zeros(g.size, bool)}
    p.mask[:] = True
    return g, s, p


def test_visible_surface_partitions_once_despite_holes_and_duplicate_addresses():
    g, s, p = _surface()
    ocean_area.measure(s)
    np.testing.assert_allclose(p.ocean_m2, g.area)
    p.mask[120] = False
    other = Plate(8, g.size, p.axis, 0.)
    other.mask[80] = True
    s.plates.append(other)
    ocean_area.measure(s)
    assert s.ocean_coverage['missing_m2'] == 0
    assert s.ocean_coverage['unread'] == 1
    assert p.ocean_m2[p.mask].sum()+other.ocean_m2[80] == pytest.approx(g.area.sum())
    assert (p.ocean_m2[g.nbr[120]] > g.area[g.nbr[120]]).any()
    assert p.ocean_m2[80]+other.ocean_m2[80] == pytest.approx(g.area[80])


def test_buried_footprint_is_frozen_until_reexposure_and_missing_area_is_explicit():
    g, s, p = _surface()
    p.mask[120] = False
    ocean_area.measure(s)
    nb = g.nbr[120]
    j = nb[np.argmax(p.ocean_m2[nb]-g.area[nb])]
    before = p.ocean_m2[j]
    assert before > g.area[j]
    p.under[j] = 1
    p.mask[120] = True
    p.mask[g.nbr[400]] = False
    p.mask[400] = False
    ocean_area.measure(s)
    assert p.ocean_m2[j] == before
    assert s.ocean_coverage['hidden_m2'] == before
    assert s.ocean_coverage['missing_m2'] == pytest.approx(g.area[400])
    assert s.ocean_coverage['exposed_m2']+g.area[400] == pytest.approx(g.area.sum())
    p.under[j] = 0
    ocean_area.measure(s)
    assert p.ocean_m2[j] == pytest.approx(g.area[j])


def test_spherical_rotation_preserves_total_represented_ocean():
    g, s, p = _surface()
    p.Q = fields.rotation(np.ones(3)/np.sqrt(3.), .327)
    s.world['cont'] = g.xyz[:, 0] > .2
    ocean_area.measure(s)
    assert p.ocean_m2.sum() == pytest.approx(g.area[~s.world['cont']].sum())
    assert s.ocean_coverage['missing_m2'] == 0.


def test_no_ocean_carriers_cannot_supply_an_ocean():
    g, s, p = _surface()
    p.cont[:] = True
    ocean_area.measure(s)
    assert s.ocean_coverage['exposed_m2'] == 0.
    assert s.ocean_coverage['missing_m2'] == pytest.approx(g.area.sum())


def test_same_motion_conflict_does_not_charge_new_burial_or_erase_prior_crossing():
    g, s, p = _surface()
    p.speed = 3.
    ocean_area.measure(s)
    p.under[1] = 2
    slots = np.zeros(g.size, int)
    slots[2] = 1
    omega = np.array([p.axis*p.speed, -p.axis*p.speed])
    ocean_area.exclude_corotation(p, np.arange(g.size)<3, slots, omega)
    np.testing.assert_allclose(p.ocean_m2[:4], [0., *g.area[1:4]])


@pytest.mark.skipif(not (DATA/'mantle/visc.sh08').exists(), reason='viscosity profile missing')
def test_consumer_and_slab_ledgers_charge_the_same_removed_area():
    g = CubeSphere(32)
    s = PlateSim(g, seed=1001, params=dict(threads=1, claim_rule='footprint', flow_power='physical'))
    removed = 0.
    for _ in range(10):
        s.step()
        assert s.slab_supply['removed_m2'] == pytest.approx(s.consumed_pending.sum())
        removed += s.slab_supply['removed_m2']
    assert removed > 0.
