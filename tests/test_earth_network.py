"""Prescribed network motion without external reconstruction files."""
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from scripts import earth_forced, earth_motion, earth_network


def line_stage(folder, speed, second=1.):
    # Two rigid margins and two network cells. At +x, omega_z gives northward speed.
    g = SimpleNamespace(size=4, xyz=np.tile([1., 0., 0.], (4, 1)), radius=1e6,
                        area=np.full(4, 1e6), dist=np.ones((4, 2)),
                        nbr=np.array([[-1, 1], [0, 2], [1, 3], [2, -1]]))
    np.savez(folder/'040.npz', age=40, owner=[7, -1, -1, 987654321], ids=[7, 987654321],
             omega=[[0., 0., 0.], [0., 0., .001]], missing=[], network=[1, 2],
             velocity=[[0., speed, 0.], [0., second, 0.]])
    return g


@pytest.mark.parametrize('v,prior,change', [
    (1., 7, True), (.6, 7, False), (.6, 987654321, True), (.6, 88, False),
    (.75, 7, False), (.751, 7, True), (0., 987654321, False)])
def test_half_cell_gain_and_proposed_incumbent(tmp_path, v, prior, change):
    g = line_stage(tmp_path, v)
    before, _, old = earth_forced.load_stage(tmp_path, 40, g)
    assert before.tolist() == [7, 7, 987654321, 987654321]
    assert 'network_rule' not in old
    new, _, stats = earth_forced.load_stage(tmp_path, 40, g, incumbent=np.full(4, prior))
    if change:
        before[1] = 987654321
    np.testing.assert_array_equal(new, before)
    assert stats['network_rule'] == 'persist'
    assert stats['network_changed_km2'] == float(change)
    assert stats['network_error_km_myr'] == pytest.approx((1-v if change else v)/2)


def test_missing_velocity_blocks_growth_and_preserves_nearest(tmp_path):
    g = line_stage(tmp_path, 1., second=np.nan)
    new, _, stats = earth_forced.load_stage(tmp_path, 40, g, incumbent=np.full(4, 987654321))
    assert new.tolist() == [7, 7, 987654321, 987654321]
    assert stats['network_missing'] == 1
    assert stats['network_error_km_myr'] == 1.
    # Neither side can seed a proposal without a resolved rigid margin.
    proposed = earth_network.propose(g, new, np.zeros(4, bool), np.array([7, 987654321]),
                                    np.zeros((2, 3)), np.array([1, 2]), np.zeros((2, 3)))
    np.testing.assert_array_equal(proposed, new[1:3])


def test_read_incumbent_from_motion_domain_and_include_remnants():
    sim = SimpleNamespace(owner=np.array([2, 8, 5, 3, -1]), material_owner=np.full(5, 2), remnants={8: 701})
    mapping = earth_network.incumbents(sim, {101: SimpleNamespace(id=2), 301: SimpleNamespace(id=5)})
    assert mapping.tolist() == [101, 701, 301, -1, -1]


def test_launcher_routes_network_rule_to_prescribed_only(tmp_path, monkeypatch):
    commands = []

    class Free:
        def __init__(self, command):
            commands.append(command)

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def poll(self):
            return 0

        def wait(self):
            return 0

    monkeypatch.setattr(earth_motion.subprocess, 'Popen', Free)
    monkeypatch.setattr(earth_motion.subprocess, 'run', lambda command, check: commands.append(command))
    monkeypatch.setattr(earth_motion, 'compare', lambda root: None)
    flags = ['--network-rule', 'nearest']
    for mode in ('--report', '--out'):
        monkeypatch.setattr(sys, 'argv', ['earth_motion', mode, str(tmp_path/'run'), *flags])
        if mode == '--report':
            with pytest.raises(SystemExit):
                earth_motion.main()
        else:
            earth_motion.main()
    free, stages, prescribed = commands
    assert '--network-rule' not in free and '--network-rule' not in stages
    assert 'scripts.earth_forced' in prescribed and prescribed[-2:] == flags
    with pytest.raises(ValueError, match='network rule'):
        earth_motion.coverage([{}]*12+[dict(network_rule='persist')])
