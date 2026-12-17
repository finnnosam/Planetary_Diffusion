"""Prescribed motion domains and map display on synthetic globes."""
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from scripts import earth_frame, earth_motion, historical_start
from scripts.historical_start import advect_domains


def test_reject_material_island_keep_raster_and_fill_gap():
    g = CubeSphere(12)
    start = np.where(g.xyz[:, 0] > 0, 3, 4)
    material = start.copy()
    material[g.xyz[:, 0] > .95] = 4
    original = material.copy()
    departure = start.copy()
    departure[np.argmax(g.xyz[:, 0])] = -1
    moved = advect_domains(g, departure, {3: np.eye(3), 4: np.eye(3)}, material, {})
    np.testing.assert_array_equal(moved, start)
    np.testing.assert_array_equal(material, original)
    with pytest.raises(ValueError, match='No live'):
        advect_domains(g, departure, {12: np.eye(3)}, material, {})


@pytest.mark.parametrize('reverse', [False, True])
def test_backtrace_and_overlap_use_rotated_winner_in_either_order(reverse):
    g = CubeSphere(12)
    x, y, _ = g.xyz.T
    start = np.where(x > 0, 3, 4)
    rotations = {3: rotation(np.array([0., 0., 1.]), np.pi/2), 4: np.eye(3)}
    if reverse:
        rotations = dict(reversed(rotations.items()))
    material = np.where(y > 0, 7, 4)
    moved = advect_domains(g, start, rotations, material, {7: 3})
    assert np.all(moved[y > .01] == 3)
    assert np.all(moved[(x < -.01) & (y < -.01)] == 4)
    assert set(np.unique(moved)) == {3, 4}


def test_map_registration_direction_and_present_identity(tmp_path, monkeypatch):
    pole = np.array([0., 0., 1.])
    monkeypatch.setitem(sys.modules, 'pygplates', SimpleNamespace(RotationModel=lambda path: 'atlas'))
    monkeypatch.setattr(historical_start, 'reconstruction', lambda: ('muller', None))
    monkeypatch.setattr(earth_frame, 'atlas_path', lambda mode: tmp_path)
    monkeypatch.setattr(earth_frame, '_rotation', lambda model, k, age:
                        rotation(pole, np.pi/2 if age and model == 'atlas' else 0.))
    z = np.arange(180*360.).reshape(180, 360)
    (aligned, angle), (today, a) = earth_frame.comparison_maps([150, 0], [z, z])
    assert angle == pytest.approx(90.) and a == 0.
    np.testing.assert_allclose(aligned, np.roll(z, -90, axis=1), atol=1.e-9)
    np.testing.assert_array_equal(today, z)
    with pytest.raises(ValueError, match='finite'):
        list(earth_frame.comparison_maps([150], [z[:1]]))


def test_report_cannot_change_prescribed_history(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--report', str(tmp_path), '--advect-domains'])
    with pytest.raises(SystemExit):
        earth_motion.main()

@pytest.mark.parametrize('options', [['--advect-domains', '--arm', 'flow_power=measured'], ['--no-advect-domains'],
                                     ['--report', 'prior']])
def test_material_crossings_require_new_physical_domains(monkeypatch, options):
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--crossing-rule', 'burial', *options])
    with pytest.raises(SystemExit):
        earth_motion.main()


def test_reject_mixed_crossing_histories():
    with pytest.raises(ValueError, match='crossing rule'):
        earth_motion.coverage([{}]*12 + [dict(crossing_rule='burial')])
    with pytest.raises(ValueError, match='retirement rule'):
        earth_motion.coverage([{}]*12 + [dict(retain_continents=True)])
    with pytest.raises(ValueError, match='refill rule'):
        earth_motion.coverage([{}]*12 + [dict(conserve_refills=True)])


def test_motion_default_and_historical_controls():
    from scripts.earth_forced import configure_motion
    defaults = earth_motion.motion_parameters(None)
    assert defaults == dict(flow_power='physical', mantle_interface='partial')
    assert earth_motion.motion_parameters('mantle_water_rule=continuous') == dict(
        defaults, mantle_water_rule='continuous')
    sim = SimpleNamespace(p=defaults)
    configure_motion(sim)
    assert sim.advect_domains and sim.retain_continents and sim.parent_frame == 'retain'
    assert sim.crossing_rule == 'incoming' and sim.conserve_refills
    from planet_tectonics.ocean_area import claim_rule
    assert claim_rule(sim) == 'footprint'
    assert defaults == dict(flow_power='physical', mantle_interface='partial')
    prior = SimpleNamespace(p=dict(defaults, claim_rule='nearest'))
    configure_motion(prior, crossing_rule='material')
    assert prior.crossing_rule == 'material' and claim_rule(prior) == 'nearest'
    control = SimpleNamespace(p=earth_motion.motion_parameters('mantle_interface=open'))
    configure_motion(control, advect_domains=True, weld_continents=True)
    assert control.p['mantle_interface'] == 'open' and control.crossing_rule == 'material'
    assert not hasattr(control, 'retain_continents')
    old = SimpleNamespace(p=earth_motion.motion_parameters('flow_power=measured'))
    configure_motion(old)
    assert vars(old) == dict(p=dict(flow_power='measured'))

def test_only_fresh_physical_domains_change_the_crossing_default():
    from scripts.earth_forced import resolve_crossing_rule
    assert resolve_crossing_rule(True, 'physical', None) == 'material'
    assert resolve_crossing_rule(True, 'physical', 'domain') == 'domain'
    assert resolve_crossing_rule(True, 'physical', 'burial') == 'burial'
    assert resolve_crossing_rule(True, 'physical', 'incoming') == 'incoming'
    with pytest.raises(ValueError, match='physical'):
        resolve_crossing_rule(False, 'physical', 'incoming')
    assert resolve_crossing_rule(False, 'physical', None) == 'domain'
    assert resolve_crossing_rule(True, 'measured', None) == 'domain'
    with pytest.raises(ValueError, match='physical'):
        resolve_crossing_rule(True, 'measured', 'material')
