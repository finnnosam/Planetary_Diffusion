"""Late development branches must reproduce uninterrupted evolution."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.plate_checkpoint import save, restore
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
