"""Pass 138 (journal 195): docked arc crust on an oceanic overriding plate must reach an arc band. On a staircase
trench a node's band can hold only itself (d = 0, three sigma from the band's centre); spread_to_band then put the
whole docked volume on that one node (the 168 km step behind pass 137's 9,540 m tower). spread_to_band_owner routes
it to the nearest trench node of the plate that owns a band, as trench_flux 'consumed' routes the arc flux.
Pass 139 (journal 196): 'owner' funnels several trench nodes' volume onto a band that just owns; spread_to_band_area
gives each docked volume a band no smaller than the area it docked with."""
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.crust_kernels import spread_to_band, spread_to_band_area, spread_to_band_owner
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


def test_area_rule_spreads_a_cut_band_no_thicker_than_what_docked():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    varea = np.where(vol > 0, g.area[k], 0.)              # 5 km of crust over one cell docked
    new = spread_to_band_area(vol, varea, near, d, band, d0, sg, g.area, own, g.nbr)
    assert np.isclose((new*g.area).sum(), vol.sum())
    assert new[k] < .05*5e3                               # only its Gaussian share as a band node at d = 0
    assert new.max() <= 5e3*(1+1e-9)
    assert ((new*g.area)[d > .5*h]).sum() > .95*vol.sum()  # the rest behind the trench


def _funnel():
    g = CubeSphere(48)
    x, y, z = g.xyz.T
    h = np.sqrt(g.area.mean())
    trench = (np.abs(z) < .5*h/g.radius) & (x > 0)
    lab = np.where(trench, np.arange(g.size), -1).astype(np.int64)
    near, d = nearest_label(lab, g.nbr, g.dist)
    band = (z > 0) & (d < 6*h)
    own = np.zeros(g.size, np.int64)
    d0, sg = 2*h, .7*h
    tr = np.flatnonzero(trench)
    tr = tr[np.argsort(np.arctan2(y[tr], x[tr]))]
    m = tr.size//2
    ks = tr[m-2:m+3]                                      # five trench nodes along the line; the middle one keeps
    for kk in ks:                                         # two band nodes, the others none
        band[near == kk] = False
    b2 = np.flatnonzero((z > 0) & (d < 6*h) & (near == ks[2]))
    band[b2[np.argsort(np.abs(d[b2]-d0))[:2]]] = True
    vol = np.zeros(g.size); varea = np.zeros(g.size)
    for kk in ks[1:4]:                                    # 20 km over one cell docked behind each of three nodes
        j = np.flatnonzero((near == kk) & (z > 0) & (np.arange(g.size) != kk))
        j = j[np.argmin(d[j])]
        vol[j] = 20e3*g.area[j]; varea[j] = g.area[j]
    return g, near, d, band, own, d0, sg, h, vol, varea


def test_owner_funnels_onto_a_two_node_band_and_the_area_rule_does_not():
    g, near, d, band, own, d0, sg, h, vol, varea = _funnel()
    owner = spread_to_band_owner(vol, near, d, band, d0, sg, g.area, .5*h, own, g.nbr, g.dist)
    assert owner.max() > 20e3                             # pass 138's defect: three nodes' crust on two band nodes
    new = spread_to_band_area(vol, varea, near, d, band, d0, sg, g.area, own, g.nbr)
    assert np.isclose((new*g.area).sum(), vol.sum())
    assert new.max() <= 20e3*(1+1e-9)


def test_area_rule_is_the_old_one_where_every_band_covers_what_docked():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    whole = (g.xyz[:, 2] > 0) & (d < 6*h)
    src = np.flatnonzero(whole & (near >= 0))[::40]
    vol = np.zeros(g.size); vol[src] = 1e12
    varea = np.where(vol > 0, .2*g.area, 0.)
    old = spread_to_band(vol, near, d, whole, d0, sg, g.area)
    new = spread_to_band_area(vol, varea, near, d, whole, d0, sg, g.area, own, g.nbr)
    assert np.allclose(old, new, rtol=1e-12, atol=1e-9)


def test_area_rule_leaves_crust_with_no_band_on_its_node():
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    varea = np.where(vol > 0, g.area, 0.)
    new = spread_to_band_area(vol, varea, near, d, np.zeros(g.size, bool), d0, sg, g.area, own, g.nbr)
    src = np.flatnonzero(vol)[0]
    assert np.isclose(new[src]*g.area[src], vol[src]) and np.isclose((new*g.area).sum(), vol.sum())


def test_area_rule_crosses_the_plate_to_another_piece_of_its_trench():
    """journal 196 section 3: real trenches come in separate pieces; a piece with no band reaches the next piece over
    the plate's nodes rather than keeping its crust."""
    g = CubeSphere(48)
    x, y, z = g.xyz.T
    h = np.sqrt(g.area.mean())
    line = np.flatnonzero((np.abs(z) < .5*h/g.radius) & (x > 0))
    line = line[np.argsort(np.arctan2(y[line], x[line]))]
    m = line.size//2
    piece = line[m+3:m+6]                                 # a short piece of trench with gaps of three on each side
    trench = np.zeros(g.size, bool); trench[line[:m]] = True; trench[piece] = True; trench[line[m+9:]] = True
    lab = np.where(trench, np.arange(g.size), -1).astype(np.int64)
    near, d = nearest_label(lab, g.nbr, g.dist)
    assert not np.isin(g.nbr[piece], np.flatnonzero(trench & ~np.isin(np.arange(g.size), piece))).any()
    band = (z > 0) & (d < 6*h) & ~np.isin(near, piece)    # the piece has no band
    own = np.zeros(g.size, np.int64)
    d0, sg = 2*h, .7*h
    j = np.flatnonzero((near == piece[1]) & (z > 0) & (d > 0))
    j = j[np.argmin(d[j])]
    vol = np.zeros(g.size); varea = np.zeros(g.size)
    vol[j] = 20e3*g.area[j]; varea[j] = g.area[j]
    new = spread_to_band_area(vol, varea, near, d, band, d0, sg, g.area, own, g.nbr)
    assert np.isclose((new*g.area).sum(), vol.sum())
    assert new[j] == 0. and new.max() < .5*20e3           # all of it on the other pieces' bands
    assert ((new*g.area)[band]).sum() > (1-1e-12)*vol.sum()


def test_area_rule_leaves_a_one_node_plate_across_plates():
    """A speck of a plate (one node among others) has no plate of its own to cross; the walk goes on across plates."""
    g, near, d, band, own, d0, sg, h, k, vol = _fixture()
    own = own.copy(); own[k] = 1
    varea = np.where(vol > 0, g.area[k], 0.)
    new = spread_to_band_area(vol, varea, near, d, band, d0, sg, g.area, own, g.nbr)
    assert np.isclose((new*g.area).sum(), vol.sum())
    assert new[k] < .05*5e3 and new.max() <= 5e3*(1+1e-9)
