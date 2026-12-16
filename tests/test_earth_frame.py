"""Registration of 250 Ma ranks, with synthetic geometry only."""
import sys

import numpy as np
import pytest

from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from scripts import earth_frame, earth_motion, earth_start


def test_rigid_registration_and_sign():
    source = np.vstack([np.eye(3), [-1., 0., 0.]])
    r = rotation(np.array([0., 0., 1.]), .6)
    target = source@r.T
    w = np.arange(1., 5.)
    np.testing.assert_allclose(earth_frame.rigid_fit(source, target, w), r, atol=1e-12)
    assert np.linalg.det(earth_frame.rigid_fit(source, -target, w)) == pytest.approx(1.)
    with pytest.raises(ValueError, match='directions'):
        earth_frame.rigid_fit(source[:1], target[:1], w[:1])


def test_continuous_registration_across_cube_seams():
    g = CubeSphere(32)
    xyz = g.xyz.copy()
    ok = xyz[:, 0] > 0
    new = xyz@rotation(np.array([0., 0., 1.]), .18).T
    new[~ok] = np.nan
    result, width = earth_frame.continuous(g, xyz, new, ok)
    assert 0 < width < 11
    assert (np.linalg.norm(result[ok]-new[ok], axis=1).mean()
            < np.linalg.norm(xyz[ok]-new[ok], axis=1).mean())
    np.testing.assert_allclose(np.linalg.norm(result, axis=1), 1., atol=1e-12)
    assert np.min(earth_frame.area_ratios(g, result)) > 0
    assert np.max(earth_frame.area_ratios(g, -xyz)) < 0
    np.testing.assert_array_equal(g.xyz, xyz)
    same, width = earth_frame.continuous(g, xyz, xyz, ok)
    assert width == 0
    np.testing.assert_array_equal(same, xyz)
    with pytest.raises(ValueError, match='finite'):
        earth_frame.continuous(g, xyz, new, ~ok)


def test_sampling_maps_from_muller_to_paleomap(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from scripts import historical_start
    m = rotation(np.array([1., 0., 0.]), -.2)
    p = rotation(np.array([0., 0., 1.]), .5)
    g = CubeSphere(8)
    c = g.xyz[:, 0] > 0.
    monkeypatch.setitem(sys.modules, 'pygplates', SimpleNamespace(RotationModel=lambda path: p))
    monkeypatch.setattr(historical_start, 'reconstruction', lambda: (m, None))
    monkeypatch.setattr(earth_frame, '_rotation', lambda model, k, age: model if k == 701 else None)
    monkeypatch.setattr(earth_frame, 'atlas_path', lambda mode: tmp_path)
    (tmp_path/'PALEOMAP_PlateModel.rot').write_text('example')
    out, meta = earth_frame.directions(g, c, 'africa')
    np.testing.assert_allclose(out, g.xyz@m@p.T, atol=1e-12)
    assert meta['method'] == 'africa'
    monkeypatch.setattr(earth_frame, 'matched', lambda *args: (np.full((g.size, 2), -1), None))
    with pytest.raises(ValueError, match='Insufficient continental ties'):
        earth_frame.directions(g, c, 'smooth')


def test_frame_flag_needs_fresh_inversion_and_original_mask(tmp_path, monkeypatch):
    opt = ['--relief-frame', 'smooth']
    out = str(tmp_path/'run')
    for args in (['--independent'], ['--from-run', out], ['--reconcile-coasts', 'attached']):
        with pytest.raises(SystemExit):
            earth_start.main(['--out', out, *args, *opt])
    for args in (['--report', out], ['--out', out, '--reconcile-coasts']):
        monkeypatch.setattr(sys, 'argv', ['earth_motion', *args, *opt])
        with pytest.raises(SystemExit):
            earth_motion.main()
    assert not (tmp_path/'run').exists()

    def stop(args):
        assert args[-2:] == opt
        raise RuntimeError('Reached Earth Start')

    monkeypatch.setattr(earth_motion.subprocess, 'Popen', stop)
    monkeypatch.setattr(sys, 'argv', ['earth_motion', '--out', out, *opt])
    with pytest.raises(RuntimeError, match='Reached Earth Start'):
        earth_motion.main()
