"""Pass 94 (journal 124): water_load_rule. 'parts' (as built) water-loads a thinned crust's own Airy depth wherever it
lies below sea level, also under a sediment fill booked as a dry load; 'column' decides once per column, by its
air-loaded local level (1-D Airy), as elevation_check's gate reads it."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P
from planet_tectonics.isostasy import sediment_column

BASE = {'water_volume_km3': None, 'erosion': False, 'threads': 1, 'lithosphere': 'none',
        'crust_density_rule': 'uniform'}


def _surface(rule, solid_sed_m, thick_m=31e3):
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={**BASE, 'water_load_rule': rule})
    sim.state()
    w = sim.world
    cont = w['cont']
    w['thick'] = np.where(cont, thick_m, w['thick'])
    w['sed'] = np.where(cont, solid_sed_m, w['sed'])
    sim.sea_level = 0.
    return sim, sim.elevation(), cont


def test_default_is_displaced():
    assert P.PARAMS['water_load_rule'] == 'displaced'   # adopted pass 164 (journal 225)
    with pytest.raises(ValueError):
        _surface('nonsense', 0.)


def _levels(sim, cont, solid):
    p = sim.p
    rc, rm, rw = p['rho_crust'], p['rho_mantle'], p['rho_water']
    sh, sm_dry, _ = sediment_column(np.where(cont, solid, 0.), cont, p)
    own = p['cont_ref_elev_m']+(31e3-p['cont_ref_thick_m'])*(rm-rc)/rm
    return own, sh, sm_dry, rm, rw


def test_dry_fill_is_not_water_loaded_under_column():
    solid = 2500.                                     # fills the thinned crust's depth above sea level
    s0, z0, cont = _surface('parts', solid)
    s1, z1, _ = _surface('column', solid)
    own, sh, sm_dry, rm, rw = _levels(s1, cont, solid)
    assert own < 0
    assert np.all(own+sh[cont]-sm_dry[cont]/rm > 0)                  # dry on the column's own level
    assert np.all(own*rm/(rm-rw)+sh[cont] > 0)                       # and on the as-built criterion
    # the same dry load either way: the rules differ by the crust's water term alone, on every continental node
    d = (z0-z1)[cont]
    assert np.allclose(d, own*rw/(rm-rw), atol=1e-6), (d.min(), d.max(), own*rw/(rm-rw))
    assert np.allclose(z0[~cont], z1[~cont], atol=1e-6)


def test_wet_column_is_the_same_under_both():
    solid = 50.                                        # a thin cover: the column stays under the sea
    s0, z0, cont = _surface('parts', solid)
    s1, z1, _ = _surface('column', solid)
    own, sh, sm_dry, rm, rw = _levels(s1, cont, solid)
    assert np.all(own+sh[cont]-sm_dry[cont]/rm < 0) and np.all(own*rm/(rm-rw)+sh[cont] < 0)
    assert np.allclose(z0, z1, atol=1e-6)


class _Airy:
    def __init__(self, density):
        self.density = density

    def deflection(self, mass):
        return mass/self.density


def test_displacement_local_balance_including_emergence_and_drowning():
    from planet_tectonics.surface import displaced_surface

    rm, rw = 3300., 1030.
    base = np.array([-2000., -100., 0., 500., 100.])
    height = np.array([1000., 1500., 300., 100., -1000.])
    mass = height*2400.
    z = displaced_surface(base, height, mass, rm, rw, _Airy(rm), _Airy(rm-rw))
    water_change = np.maximum(-z, 0.)-np.maximum(-base, 0.)
    assert np.allclose(rm*(base+height-z), mass+rw*water_change)
    assert z[1] > 0 and z[-1] < 0


def test_displaced_load_is_continuous_at_emergence():
    # Change the fill of just one column through the dry Airy threshold. The switch of the entire
    # load in the older rule moves the surface hundreds of metres at a single node.
    sim, _, cont = _surface('displaced', 0.)
    sim.p['sediment_compaction'] = False
    p = sim.p
    threshold = (7000.*(p['rho_mantle']-p['rho_crust'])-p['cont_ref_elev_m']*p['rho_mantle']) / (
        p['rho_mantle']-p['rho_sediment'])
    i = np.flatnonzero(cont)[0]
    sim.world['sed'][i] = threshold-.001
    lo = sim.elevation()
    sim.world['sed'][i] = threshold+.001
    hi = sim.elevation()
    assert np.max(np.abs(hi-lo)) < .01


def test_displaced_solve_is_a_read_and_holds_volume():
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={'threads': 1, 'water_load_rule': 'displaced'})
    sim.step()
    level = sim.sea_level
    z = sim.elevation()
    assert level == sim.sea_level
    assert np.array_equal(z, sim.elevation())
    assert np.isclose(np.sum(np.maximum(-z, 0.)*g.area), sim.p['water_volume_km3']*1e9, rtol=1e-10)


@pytest.mark.parametrize('n', [24, 48, 217])
def test_displaced_flexure_reproduces_uniform_load_and_keeps_production_modes(n):
    from planet_grid.sphere_flexure import SphereFlexure

    g = CubeSphere(n)
    sim = P.PlateSim(g, seed=3, params={**BASE, 'water_load_rule': 'displaced'})
    rm, rw = sim.p['rho_mantle'], sim.p['rho_water']
    for fx, density in ((sim.flex_dry, rm), (sim.flex_wet, rm-rw)):
        assert (fx.lmax+1)**2 <= g.size
        assert abs(np.median(fx.deflection(np.full(g.size, density)))-1.) < .01
        if n == 217:
            original = SphereFlexure.for_graph(g, sim.p['te_m'], rho_load=1., rho_mantle=density, nthreads=1)
            load = np.random.default_rng(225).normal(size=g.size)
            np.testing.assert_array_equal(fx.deflection(load), original.deflection(load))
