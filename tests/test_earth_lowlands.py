"""Native path accounting for Earth Start short replays."""
from types import SimpleNamespace

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_history import projection
from scripts.earth_lowlands import LowlandPaths, transitions


def test_initial_and_final_areas_balance_with_unmatched_and_zero_height():
    a = np.arange(1, 9)*1e6
    start = np.array([200., 10., 180., 100., 0., 310., 10., -2.])
    end = np.array([0., 200., 205., 100., 10., 11., 70., 1.])
    cont = np.arange(8) < 6
    matched = cont & (np.arange(8) != 3)
    data, codes = transitions(a, cont, matched, start, end)
    assert data['area_km2'] == dict(initial=10., flooded=1., stayed=2., rose=3., unmatched=4.,
                                    emerged=5., lowered=6., final_matched=13., paired_dry=11.)
    assert data['paired_median_m'] == [310., 11.]
    np.testing.assert_array_equal(codes, [2,3,4,5,0,1,1,0])
    none, _ = transitions(a, cont, np.zeros(8, bool), start, end)
    assert none['paired_median_m'] == [None, None]
    assert none['area_km2']['unmatched'] == 10.


def test_rotation_uses_original_positions_and_rejects_reacquired_nodes(tmp_path):
    g = CubeSphere(8)
    plate = SimpleNamespace(id=7, Q=np.eye(3))
    z = np.where(g.xyz[:,0] > 0, 100., -3000.)
    s = SimpleNamespace(g=g, owner=np.full(g.size, 7), plates=[plate], world={'cont':np.ones(g.size, bool)},
                        state=lambda: dict(elevation_m=z))
    paths = LowlandPaths(s)
    plate.Q = np.array([[0.,-1.,0.], [1.,0.,0.], [0.,0.,1.]])
    j = nearest_nodes(g, g.xyz@plate.Q.T)
    s.owner[j[0]] = 9
    s.world['cont'][j[1]] = False
    paths.advance(s)
    s.owner[:] = 7
    s.world['cont'][:] = True
    paths.advance(s)
    np.testing.assert_array_equal(paths.index, j)
    np.testing.assert_array_equal(paths.matched, np.arange(g.size) >= 2)
    report = paths.finish(s, tmp_path, 'test')
    assert report['raw']['area_km2']['flooded'] > 0
    with np.load(tmp_path/'test-lowlands.npz') as d:
        assert int(d['n']) == 8
        np.testing.assert_array_equal(d['raw'], d['marine'])
    s.plates = []
    paths.advance(s)
    assert not paths.matched.any()


def test_projection_samples_the_same_cells_at_finer_scale():
    mask, i, j = projection(71)
    fine, y, x = projection(71, rows=720)
    np.testing.assert_array_equal(mask, fine)
    np.testing.assert_array_equal(y//4, i)
    np.testing.assert_array_equal(x//4, j)
