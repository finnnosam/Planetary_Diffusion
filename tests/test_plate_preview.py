"""Development previews and the loading level needed to replay committed surfaces."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts import preview_plates as preview
from scripts import preview_surface
from scripts.simulate_plates import summary


def test_settings_and_seed_guards():
    assert preview.overrides('thickening_local_isostasy=true,te_m=35000') == {
        'thickening_local_isostasy': True, 'te_m': 35000.}
    for spec in ('bogus=1', 'te_m=nan', 'threads=5', 'dt_myr=10', 'te_m=1,te_m=3'):
        with pytest.raises(ValueError):
            preview.overrides(spec)
    for args in (['--n', '48'], ['--seeds', '2001'], ['--seeds', '1001,1001'], ['--years', '251']):
        with pytest.raises(SystemExit):
            preview.main(args)
    with pytest.raises(SystemExit):
        preview_surface.main(['unused', '--arm', 'flow_slope=column'])


def test_prefix_retains_start_time_and_averages_samples():
    row = preview.simulate(1001, 48, 6, {})
    assert [s['time_myr'] for s in row['samples']] == [-249., -244.]
    for key in preview.METRICS:
        assert row['mean'][key] == np.mean([s[key] for s in row['samples']])
    with pytest.raises(ValueError):
        preview.comparison([row], [dict(row, seed=1002)])


@pytest.mark.parametrize('threads', [1, 2])
def test_frozen_replay_loading_and_legacy_recovery(threads):
    sim = PlateSim(CubeSphere(48), seed=7, t0=-1., params={'threads': threads})
    sim.step()
    snap = sim.state()
    assert 'loading_sea_level_m' not in snap
    level = summary(sim, snap)['loading_sea_level_m']
    assert level != sim.sea_level
    frozen = preview_surface.FrozenSurface(sim.g, snap, sim.p)
    for loading in (level, None):
        _, p95, peak = frozen.baseline(snap, loading)
        assert p95 < .01 and peak < .1
        assert frozen.sea_level == pytest.approx(level, abs=.01)
    bad = dict(snap, elevation_m=snap['elevation_m']+10.)
    with pytest.raises(ValueError, match='Cannot reproduce'):
        frozen.baseline(bad, level)
    old = preview_surface.FrozenSurface(sim.g, snap, dict(sim.p, water_load_rule='column'))
    with pytest.raises(ValueError, match='Missing loading sea'):
        old.baseline(snap, None)


def test_isolated_erosion_matches_solver_and_leaves_input_untouched():
    sim = PlateSim(CubeSphere(48), seed=7, t0=-1., params={'threads': 1})
    sim.step()
    snap = sim.state()
    copy = {k: v.copy() for k, v in snap.items() if isinstance(v, np.ndarray)}
    frozen = preview_surface.FrozenSurface(sim.g, snap, sim.p)
    frozen.sea_level = sim.loading_sea_level
    trial = frozen.eroded(snap)
    sim.sea_level = sim.loading_sea_level
    # Compare with the production kernel on the same float32 snapshot inputs.
    sim.world = dict(frozen.world)
    sim.dyn = frozen.dyn
    rock, sediment = sim._erode(sim.world['thick'])
    expected = sim.elevation(sim.world['thick']+rock, sim.world['sed']+sediment)
    np.testing.assert_array_equal(trial['elevation_m'], expected)
    assert np.any(trial['crust_thickness_m'] != snap['crust_thickness_m'])
    for name, value in copy.items():
        np.testing.assert_array_equal(snap[name], value)
