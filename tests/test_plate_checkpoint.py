"""Late development branches must reproduce uninterrupted evolution."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.plate_checkpoint import _read, _write, save, restore
from scripts.preview_branch import check, main


def test_branch_guards():
    for args in (['--cache', 'unused'], ['--build', 'unused', '--years', '5'],
                 ['--cache', 'unused', '--arm', 'arc_load_rule=typo'],
                 ['--cache', 'unused', '--arm', 'te_m=25000']):
        with pytest.raises(SystemExit):
            main(args)
    saved = dict(time_myr=np.asarray(-40.), z=np.array([np.nan, 1.]))
    check(saved, saved, 1001)
    with pytest.raises(ValueError, match='differs on z'):
        check(saved, dict(saved, z=np.array([np.nan, 2.])), 1001)
    with pytest.raises(ValueError, match='field names'):
        check(saved, {}, 1001)


def test_latest_build_skips_old_residual_arm(tmp_path, monkeypatch):
    from scripts import preview_branch
    monkeypatch.setattr(preview_branch, 'OUTPUTS', tmp_path)
    root = tmp_path/'planet-calibration'
    (root/'sweep-2'/'residual_time-arc').mkdir(parents=True)
    with pytest.raises(SystemExit):
        main(['--build', 'latest'])
    expected = root/'sweep-1'/'defaults'
    expected.mkdir(parents=True)

    def stop(folder, seed):
        assert folder == expected.resolve()
        raise RuntimeError('Selected the defaults arm')

    monkeypatch.setattr(preview_branch, 'reference', stop)
    with pytest.raises(RuntimeError, match='defaults'):
        main(['--build', 'latest'])


def test_experiment_checkpoint_isolated_from_default(tmp_path):
    path = tmp_path/'experiment.npz'
    sim = PlateSim(CubeSphere(32), seed=17, params={'threads': 1, 'start_poles': 'random'})
    sim.step()
    _write(sim, path, 'experiment')
    with pytest.raises(ValueError, match='version'):
        restore(path, 32, 17, 1)
    fresh = PlateSim(sim.g, seed=17, params=sim.p)
    result = _read(path, 32, 17, 1, 'experiment', fresh)
    assert result is fresh
    sim.step()
    result.step()
    for key, value in sim.state().items():
        np.testing.assert_array_equal(value, result.state()[key], err_msg=key)


@pytest.mark.parametrize('threads', [1, 2])
def test_checkpoint_roundtrip(tmp_path, threads):
    path = tmp_path/'state.npz'
    original = PlateSim(CubeSphere(32), seed=1001, params={'threads': threads})
    original.run(15)
    # Appears only after a subduction initiation event.
    original.slab_seed_pairs = {(np.int64(4), np.int64(90))}
    save(original, path)
    with pytest.raises(FileExistsError):
        save(original, path)
    with pytest.raises(ValueError, match='seed'):
        restore(path, 32, 1002, threads)
    copy = restore(path, 32, 1001, threads)
    assert copy.slab_seed_pairs == original.slab_seed_pairs
    for step in range(12):
        if step:
            original.step()
            copy.step()
        other = copy.state()
        for k, v in original.state().items():
            np.testing.assert_array_equal(v, other[k], err_msg=f'{step} {k}')
        assert original.ledger == copy.ledger
        assert original.erosion_totals == copy.erosion_totals
        assert original.events == copy.events
        assert len(original.plates) == len(copy.plates)
        for a, b in zip(original.plates, copy.plates):
            for k, v in vars(a).items():
                np.testing.assert_array_equal(v, vars(b)[k], err_msg=f'{step} {k}')
