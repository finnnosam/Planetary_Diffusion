"""Pass 138 (journal 195): docked arc crust on an oceanic overriding plate must reach an arc band. On a staircase
trench a node's band can hold only itself (d = 0, three sigma from the band's centre); spread_to_band then put the
whole docked volume on that one node (the 168 km step behind pass 137's 9,540 m tower). spread_to_band_owner routes
it to the nearest trench node of the plate that owns a band, as trench_flux 'consumed' routes the arc flux."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.crust_kernels import spread_to_band, spread_to_band_owner
from planet_tectonics.graphops import nearest_label


def _fixture():
    g = CubeSphere(48)
    x, y, z = g.xyz.T
    h = np.sqrt(g.area.mean())
    trench = (np.abs(z) < .5*h/g.radius) & (x > 0)       # a trench along part of the equator
    lab = np.where(trench, np.arange(g.size), -1).astype(np.int64)
    near, d = nearest_label(lab, g.nbr, g.dist)
    band = (z > 0) & (d < 6*h)                            # the overriding plate's oceanic side
    own = np.zeros(g.size, np.int64)
    d0, sg = 2*h, .7*h
    k = np.flatnonzero(trench)[np.argmax(x[trench])]     # one trench node: its band cut to itself
    band[(near == k)] = False
    band[k] = True
    src = np.flatnonzero((near == k) & (z > 0) & (np.arange(g.size) != k))[0]
    vol = np.zeros(g.size)
    vol[src] = 5e3*g.area[k]                              # 5 km over one cell's area
    return g, near, d, band, own, d0, sg, h, k, vol


def test_a_cut_band_put_the_volume_on_one_node_and_the_owner_rule_spreads_it():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    old = spread_to_band(vol, near, d, band, d0, sg, g.area)
    assert np.isclose(old[k], 5e3)                        # the defect: all of it on the trench node itself
    new = spread_to_band_owner(vol, near, d, band, d0, sg, g.area, .5*h, own, g.nbr, g.dist)
    assert np.isclose((new*g.area).sum(), vol.sum())      # conserved
    assert new[k] == 0.                                   # not on the cut node
    assert new.max() < .7*5e3                             # spread over a band (a few cells wide at n = 48)
    assert (new > 0).sum() >= 3
    assert np.all(d[new > 0] > .5*h)                      # on band nodes away from the trench line


def test_the_owner_rule_is_the_old_one_where_every_band_is_whole():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    whole = (g.xyz[:, 2] > 0) & (d < 6*h)
    src = np.flatnonzero(whole & (near >= 0))[::40]
    vol = np.zeros(g.size); vol[src] = 1e12
    key = np.where(whole, near, -1)
    shape = np.exp(-.5*((d-d0)/sg)**2)/(sg*np.sqrt(2*np.pi))
    integ = np.bincount(key[key >= 0], weights=(shape*g.area)[key >= 0], minlength=g.size)
    keep = integ[near[src]] >= .5*h                       # sources whose trench node owns its band
    vol[src[~keep]] = 0.
    old = spread_to_band(vol, near, d, whole, d0, sg, g.area)
    new = spread_to_band_owner(vol, near, d, whole, d0, sg, g.area, .5*h, own, g.nbr, g.dist)
    assert np.allclose(old, new, rtol=1e-12, atol=1e-9)


def test_a_volume_with_no_owner_on_its_plate_stays_on_its_node():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    own = np.where(near == k, 1, 0)                       # the cut node's catchment is a plate of its own
    new = spread_to_band_owner(vol, near, d, band, d0, sg, g.area, .5*h, own, g.nbr, g.dist)
    src = np.flatnonzero(vol)[0]
    assert np.isclose(new[src]*g.area[src], vol[src]) and np.isclose((new*g.area).sum(), vol.sum())
