"""Pass 154 (journal 212): `boundary_length` 'contour', the speed law's trench, ridge and collision lengths as the
contour length beside a plate's own nodes of that type (planet_grid.contour.plate_lengths)."""
import numpy as np
import pytest

from planet_grid.contour import plate_lengths
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P

AXES = {'face centre': (0., 0., 1.), 'edge midpoint': (1., 0., 1.), 'corner': (1., 1., 1.)}


def _boundary(g, pid):
    nb = g.nbr; ok = nb >= 0
    return np.any(ok & (pid[np.where(ok, nb, 0)] != pid[:, None]), 1)


@pytest.fixture(scope='module')
def g217():
    return CubeSphere(217)


@pytest.mark.parametrize('shape', ['cap', 'band'])
@pytest.mark.parametrize('where', list(AXES))
def test_contour_length_of_caps_and_bands(g217, shape, where):
    """Journal 212's acceptance, typing-free: a 30 deg cap and a +-15 deg band about a great circle, axis at a face
    centre, a cube-edge midpoint and a corner, every boundary node flagged (trench, ridge, collision in turn): each
    plate's contour length within 5% of its true boundary length. The node count x h / 2 is printed beside it."""
    g = g217
    ax = np.array(AXES[where]); ax /= np.linalg.norm(ax)
    d = g.xyz@ax
    if shape == 'cap':
        pid = (d > np.cos(np.radians(30))).astype(np.int64)
        true = 2*np.pi*g.radius*np.sin(np.radians(30))
    else:
        pid = (np.abs(d) < np.sin(np.radians(15))).astype(np.int64)
        true = 2*2*np.pi*g.radius*np.cos(np.radians(15))
    b = _boundary(g, pid)
    none = np.zeros(g.size, bool)
    h = np.sqrt(g.area.mean())
    for i in range(3):
        flags = [none, none, none]; flags[i] = b
        L = plate_lengths(g, pid, flags)
        for k in (0, 1):
            assert np.all(L[[j for j in range(3) if j != i], k] == 0)
            count = (b & (pid == k)).sum()*h/2
            print(f"{shape} {where} flag {i} plate {k}: contour / true {L[i, k]/true:.3f}, count / true {count/true:.3f}")
            assert abs(L[i, k]/true-1) < .05, (shape, where, i, k, L[i, k]/true)


def test_lengths_go_to_the_flagged_side_only(g217):
    """A line flagged on one side only (a trench) is booked to that side's plate, at its full length."""
    g = g217
    ax = np.array([.3, -.5, .8]); ax /= np.linalg.norm(ax)
    pid = (g.xyz@ax > 0).astype(np.int64)
    tr = _boundary(g, pid) & (pid == 1)
    L = plate_lengths(g, pid, [tr])[0]
    assert L[0] == 0 and abs(L[1]/(2*np.pi*g.radius)-1) < .05


def test_boundary_length_option():
    """'contour' is the default since 5 Dec (journal 212) and gives every plate the measured lengths; 'nodes' keeps the
    count; an unknown value is refused."""
    assert P.PARAMS['boundary_length'] == 'contour'
    g = CubeSphere(32)
    sim = P.PlateSim(g, seed=3, params={'water_volume_km3': None, 'boundary_length': 'nodes'})
    sim.step()
    assert sim._boundary_lengths() is None
    sim = P.PlateSim(g, seed=3, params={'water_volume_km3': None})
    sim.step()
    Lb = sim._boundary_lengths()
    assert set(Lb) == {int(k) for k in np.unique(sim.owner)}
    assert all(np.all(np.isfinite(v)) and min(v) >= 0 for v in Lb.values())
    assert sum(v[0] for v in Lb.values()) > 0
    sim.p['boundary_length'] = 'other'
    with pytest.raises(ValueError):
        sim._boundary_lengths()
