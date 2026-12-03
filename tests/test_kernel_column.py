"""Pass 132 (journal 186): kernel_units. 'surface' (as built) books the kernels' surface change as solid sediment;
'column' makes every surface process carry solid volume, with heights in bulk under the model's compaction law."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics import plates as P
from planet_tectonics import shelf as shelf_mod
from planet_tectonics.isostasy import bulk_thickness, sediment_column


def _sim(units, **kw):
    sim = P.PlateSim(CubeSphere(48), seed=3, params={'threads': 1, 'kernel_units': units, **kw})
    sim.state()
    return sim


def test_default_is_column_and_unknown_units_raise():
    assert P.PARAMS['kernel_units'] == 'column'
    sim = _sim('bulk')
    with pytest.raises(ValueError):
        sim._erode(sim.world['thick'].astype(float))


def _bulk_change(sim, th, e, ds):
    """The sediment column's bulk height change plus the crust's change, node by node (before isostasy)."""
    w, p = sim.world, sim.p
    h0 = sediment_column(w['sed'], w['cont'], p)[0]
    h1 = sediment_column(w['sed']+ds, w['cont'], p)[0]
    return h1-h0+e


def test_column_closes_the_solid_ledger():
    sim = _sim('column')
    th = sim.world['thick'].astype(float)
    e, ds = sim._erode(th)
    a = sim.g.area
    moved = (np.abs(ds)*a).sum()+(np.abs(e)*a).sum()
    assert moved > 0.
    assert abs(((ds+e)*a).sum()) <= 1e-9*moved


def test_column_books_the_surface_the_kernels_set():
    """With 'column' the column's bulk change is the kernels' surface change at every node; with 'surface' it is not
    (the defect: a booked metre of solid stands more than a metre)."""
    gap = {}
    for units in ('surface', 'column'):
        sim = _sim(units)
        th = sim.world['thick'].astype(float)
        z0 = sim.elevation(th, sim.world['sed'])
        e, ds = sim._erode(th)
        bulk = _bulk_change(sim, th, e, ds)
        if units == 'column':
            dz = sim.erode_dz
            assert np.abs(bulk-dz).max() < 1e-3
        else:
            # the surface rule's intended change is its booked change: dsed + e (solid as height)
            gap[units] = np.abs(bulk-(ds+e)).max()
        del z0
    assert gap['surface'] > 1.


def test_column_kernels_reduce_to_the_built_ones_at_unit_bulk():
    """At phi0 = 0 (one metre of solid is one of surface) and hc = 0, the column surface step returns the built one
    bit for bit; the column shelf transport matches the built one to rounding."""
    sim = _sim('surface')
    g, p, w = sim.g, sim.p, sim.world
    th = w['thick'].astype(float)
    z = sim.elevation(th, w['sed'])
    lp = {**gl.DEFAULTS, 'K': gl.DEFAULTS['K']*p['erosion_K_factor'], 'Sc': p['erosion_Sc'],
          'Kd': gl.DEFAULTS['Kd']*p['erosion_Kd_factor'], 'open_edges': False, 'theta': p['erosion_theta'],
          'Kd_marine': 0.}
    K = np.full(g.size, lp['K'])
    seed = z < -1500.
    dt = p['dt_myr']*1e6/p['erosion_substeps']
    cover = np.maximum(w['sed'], 0.)
    one = np.ones(g.size)
    col = {'hc': np.zeros(g.size), 'phi0': np.zeros(g.size), 'c': np.full(g.size, 4e-4), 'b_ero': one, 'b_dep': one}
    wedge = sim._wedge_top(th)
    a = gl.surface_step(g, z, seed, None, np.ones(g.size, bool), K, lp, dt, sim.h_min, sim.bound, keep_deep=True,
                        wedge_top=wedge, cover=cover)
    b = gl.surface_step(g, z, seed, None, np.ones(g.size, bool), K, lp, dt, sim.h_min, sim.bound, keep_deep=True,
                        wedge_top=wedge, cover=cover, column=col)
    np.testing.assert_array_equal(a['z'], b['z'])
    np.testing.assert_array_equal(a['deep_m3'], b['deep_m3'])
    np.testing.assert_allclose(b['solid'], b['z']-z, rtol=0, atol=1e-9)
    ocean = gl.connected_ocean(a['z'], seed, g.nbr)
    avail = np.where(w['cont'], 1e9, np.maximum(w['sed'], 0.))
    za, aa, oa = shelf_mod.shelf_step(g, a['z'], ocean, avail, p['shelf_kappa_m2_yr'], p['shelf_wave_base_m'],
                                      p['cliff_retreat_m_yr'], dt)
    zb, ab, ob, sb = shelf_mod.shelf_step_column(g, a['z'], ocean, avail, p['shelf_kappa_m2_yr'],
                                                 p['shelf_wave_base_m'], p['cliff_retreat_m_yr'], dt, one, one)
    np.testing.assert_allclose(za, zb, rtol=0, atol=1e-9)
    np.testing.assert_allclose(oa, ob, rtol=1e-12)
    np.testing.assert_allclose(sb, zb-a['z'], rtol=0, atol=1e-9)


def test_crust_cut_upslope_stands_as_porous_sediment_downslope():
    """Creep from a bare crystalline node (bulk per solid 1) onto a bare lowland (1 / (1 - phi0)): the lowland rises
    by the cut's volume times 1 / (1 - phi0), and the solid moved is the same at both ends."""
    g = CubeSphere(8)
    i = 0
    j = int(next(k for k, ax in zip(g.nbr[i], g.axis[i]) if k >= 0 and ax))
    z = np.zeros(g.size); z[i] = 1000.
    domain = np.zeros(g.size, bool); domain[[i, j]] = True
    phi0 = .56
    b_ero = np.ones(g.size)
    b_dep = np.full(g.size, 1/(1-phi0))
    zn, solid = gl.diffuse_column(z, domain, 50., 1e3, g.nbr, g.dist, g.axis, g.area, b_ero, b_dep)
    cut = (z[i]-zn[i])*g.area[i]
    laid = (zn[j]-z[j])*g.area[j]
    assert cut > 0.
    np.testing.assert_allclose(laid, cut/(1-phi0), rtol=1e-8)
    np.testing.assert_allclose(solid[i]*g.area[i], -solid[j]*g.area[j], rtol=1e-12)


def test_column_solid_is_the_compaction_law():
    h = np.array([0., 10., 500., 3000.])
    phi0, c_km = .56, .39
    s = np.array([gl.column_solid(x, phi0, c_km/1e3) for x in h])
    np.testing.assert_allclose(bulk_thickness(s, phi0, c_km), h, atol=1e-6)
    assert gl.column_solid(-5., phi0, c_km/1e3) == -5.
